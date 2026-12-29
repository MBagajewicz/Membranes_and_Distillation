#region Title: MixPropertiesCoolPropHEOS
# Nature: Common Calculations
# Methodology: Uses CoolProp library to calculate physical and thermal properties with EOS HEOS
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#   0.0      16-May-2025    Diego Gabriel Oliva            Commented
#   0.1      24-Aug-2026    João Tupinambá                 Reject non-finite and all-zero compositions before the
#                                                          clamp-and-normalise, in the constructor and in
#                                                          set_conditions
#   0.2      18-Sep-2026    João Tupinambá                 Optional `transport_source`: an external supplier for
#                                                          viscosity and conductivity, so a consumer can obtain
#                                                          them from a tabulated model instead of the backend.
#                                                          Default None reproduces 0.1 bit for bit. SS3bu
##################################################################################################################
#endregion

import numpy as np
import CoolProp.CoolProp as CoolProp
from CoolProp.CoolProp import AbstractState

# Map property name -> AbstractState getter. Lets update_state evaluate only
# the properties a given consumer needs (big saving for HEOS mixtures).
_BULK_GETTERS = {
    "hmolar": lambda st: st.hmolar(),
    "rhomass": lambda st: st.rhomass(),
    "rhomolar": lambda st: st.rhomolar(),
    "viscosity": lambda st: st.viscosity(),
    "conductivity": lambda st: st.conductivity(),
    "cpmass": lambda st: st.cpmass(),
    "cpmolar": lambda st: st.cpmolar(),
    "molar_mass": lambda st: st.molar_mass(),
}


def _check_compositions(Z, where):
    """Reject composition rows that carry no information.

    The clamp-and-normalise applied to Z right after this call is meant for
    TRACE components: an entry at (or slightly below) zero is pushed to 1e-16
    and the row renormalised, which changes nothing physically and keeps
    CoolProp from choking on an exact zero.

    Applied to a row that is ENTIRELY zero, the same two lines do something
    quite different: every entry becomes 1e-16 and the normalisation turns
    them into 1/ncomp each. An empty composition is silently replaced by an
    EQUIMOLAR mixture that exists nowhere in the problem, and is then flashed
    as if it were real. Either the flash fails and the error names a
    composition the caller never supplied -- the symptom that concealed the
    uninitialised ZMemb[0] in Simulator_Run_HFM, reported as

        RuntimeError: CoolProp failed at P=1.0e7, T=303.15,
                      Z=[0.1667, 0.1667, 0.1667, 0.1667, 0.1667, 0.1667]

    -- or, worse, it succeeds and returns the properties of a fictitious
    fluid, with nothing anywhere to say so.

    NaN behaves the same way: a NaN row sums to NaN, normalises to NaN, and
    fails several frames deeper with no trace of its origin.

    Both are caller bugs, so they are reported here, while the offending row
    is still identifiable by state index.
    """
    Z = np.asarray(Z, dtype=float)

    bad = ~np.isfinite(Z).all(axis=1)
    if bad.any():
        k = int(np.flatnonzero(bad)[0])
        raise ValueError(
            f"[{where}] Non-finite composition at state {k} of {len(Z)}: "
            f"Z={Z[k]}. Upstream bug: a composition was left undefined "
            "(typically 0/0 where a flux vanishes) instead of being set to a "
            "physical limit."
        )

    empty = Z.sum(axis=1) <= 0.0
    if empty.any():
        k = int(np.flatnonzero(empty)[0])
        raise ValueError(
            f"[{where}] Composition at state {k} of {len(Z)} sums to zero: "
            f"Z={Z[k]}. Upstream bug: the state was never populated. It is "
            "deliberately NOT normalised to an equimolar mixture here, since "
            "that would fabricate a fluid and flash it as if it were real."
        )


class MixPropertiesCoolPropHEOS:
    """
    Thermodynamic and transport properties using CoolProp HEOS.

    Features
    --------
    - Accepts scalar or vector P, T, Z
    - Reuses persistent AbstractState objects
    - Safe PT update for gas phase
    - Centralized property update
    - Properties cached in self.props
    - Fugacity and fugacity coefficients
    """

    def __init__(
        self,
        components,
        P,
        T,
        Z,
        force_gas_phase=True,
        eos="PR",
        bulk_props=None,
        want_fugacity=True,
    ):

        self.components = components
        self.force_gas_phase = force_gas_phase
        self.eos = eos

        # Which properties to actually evaluate per flash. Defaults reproduce
        # the original behavior exactly (HEOS: full bulk set; PR: hmolar only;
        # fugacity always). Callers can pass a minimal set to skip the
        # (expensive, for HEOS) evaluation of unused properties.
        if bulk_props is None:
            if self.eos == "HEOS":
                bulk_props = ["hmolar", "rhomass", "rhomolar", "viscosity",
                              "conductivity", "cpmass", "cpmolar", "molar_mass"]
            else:
                bulk_props = ["hmolar"]
        self.bulk_props = list(bulk_props)
        self.want_fugacity = bool(want_fugacity)

        # ==========================================================
        # Convert inputs
        # ==========================================================
        self.P = np.atleast_1d(np.array(P, dtype=float))
        self.T = np.atleast_1d(np.array(T, dtype=float))
        self.Z = np.array(Z, dtype=float)

        # ==========================================================
        # Handle composition dimensions
        # ==========================================================
        # Single composition -> shape (1, ncomp)
        if self.Z.ndim == 1:
            self.Z = self.Z[np.newaxis, :]

        # ==========================================================
        # Number of states
        # ==========================================================
        self.NStates = max(
            len(self.P),
            len(self.T),
            len(self.Z)
        )


        # ==========================================================
        # Broadcasting
        # ==========================================================
        if len(self.P) == 1:
            self.P = np.full(self.NStates, self.P[0])
        if len(self.T) == 1:
            self.T = np.full(self.NStates, self.T[0])
        if len(self.Z) == 1:
            self.Z = np.tile(self.Z, (self.NStates, 1))

        # ==========================================================
        # Validation
        # ==========================================================
        if len(self.P) != self.NStates:
            raise ValueError("Invalid size for P")
        if len(self.T) != self.NStates:
            raise ValueError("Invalid size for T")
        if len(self.Z) != self.NStates:
            raise ValueError("Invalid size for Z")

        # ==========================================================
        # Avoid zero molar fractions
        # ==========================================================
        _check_compositions(self.Z, "constructor")
        self.Z[self.Z < 1e-16] = 1e-16
        # Normalize compositions
        self.Z = self.Z / self.Z.sum(axis=1, keepdims=True)

        # ==========================================================
        # Create CoolProp states
        # ==========================================================
        fluid_string = "&".join(components)
        self.states = []
        for k in range(self.NStates):
            st = AbstractState(self.eos, fluid_string)
            st.set_mole_fractions(self.Z[k])
            self.states.append(st)

        # Composition already pushed to the AbstractState objects above.
        # _comp_dirty tracks whether set_mole_fractions must be re-issued
        # (only needed when Z actually changes). Crucial for HEOS, where
        # set_mole_fractions rebuilds the mixture reducing functions.
        self._comp_dirty = False

        # ==========================================================
        # Property storage
        # ==========================================================
        self.props = [None] * self.NStates
        # Properties requested but not supported by this backend
        # (e.g. conductivity/viscosity under PR).
        self.unavailable_props = set()
        # Secondary HEOS states, built ONLY if the primary backend cannot supply
        # some requested property (see _fallback_state).
        self._fb_states = None

        # OPTIONAL EXTERNAL SUPPLIER FOR THE TRANSPORT PROPERTIES.
        #
        # When set, it must be an object exposing `viscosity(P, T, Z)` and
        # `conductivity(P, T, Z)`; `update_state` then takes those two from it
        # instead of from the backend. The point is not to save the getter call
        # -- it is that the CALLER can drop "viscosity" and "conductivity" from
        # `bulk_props`, so the backend never evaluates them at all. For a HEOS
        # mixture those two are the most expensive properties in the set.
        #
        # None (the default) leaves every path below untouched.
        self.transport_source = None

    # ==============================================================
    # IN-PLACE CONDITION UPDATE (reuse AbstractState objects)
    # ==============================================================
    def set_conditions(self, P=None, T=None, Z=None):
        """Update P, T and/or Z in place WITHOUT reconstructing the
        AbstractState objects. Returns self so calls can be chained.

        This lets a single property object be reused across the outer,
        fugacity and energy iterations of one simulation, avoiding the
        (expensive, especially for HEOS) re-creation of NStates states.
        """
        if P is not None:
            P = np.atleast_1d(np.asarray(P, dtype=float))
            if len(P) == 1:
                P = np.full(self.NStates, P[0])
            self.P = np.array(P, dtype=float)
        if T is not None:
            T = np.atleast_1d(np.asarray(T, dtype=float))
            if len(T) == 1:
                T = np.full(self.NStates, T[0])
            self.T = np.array(T, dtype=float)
        if Z is not None:
            Z = np.asarray(Z, dtype=float)
            if Z.ndim == 1:
                Z = Z[np.newaxis, :]
            if len(Z) == 1:
                Z = np.tile(Z, (self.NStates, 1))
            Z = Z.copy()
            # Same validation as the constructor. It matters MORE here: the
            # property objects are cached and reused across the outer
            # iterations of a candidate, so after the first pass every
            # composition arrives through this method and never sees the
            # constructor's check.
            _check_compositions(Z, "set_conditions")
            Z[Z < 1e-16] = 1e-16
            Z = Z / Z.sum(axis=1, keepdims=True)
            self.Z = Z
            self._comp_dirty = True
        return self

    # ==============================================================
    # SAFE UPDATE
    # ==============================================================
    def safe_update_gas(self, st, P, T):
        """
        Safe PT update with gas-phase enforcement.
        """

        # Clamp temperature
        T = np.clip(T, 150.0, 1000.0)

        # Force gas phase
        if self.force_gas_phase:
            st.specify_phase(CoolProp.iphase_gas)

        attempts = [
            (P, T),
            (P, T + 1e-8),
            (P, T + 1e-5),
            (P * 0.999, T),
        ]

        last_error = None

        for P_try, T_try in attempts:

            try:

                st.update(
                    CoolProp.PT_INPUTS,
                    P_try,
                    T_try
                )

                return

            except Exception as e:

                last_error = e

        raise RuntimeError(
            f"CoolProp failed at P={P}, T={T}, and Z={st.get_mole_fractions()}"
        ) from last_error

    # ==============================================================
    # UPDATE SINGLE STATE
    # ==============================================================
    def _fallback_state(self, k):
        """HEOS state for node k, used only for properties the primary backend
        cannot evaluate.

        CoolProp's cubic backends (PR, SRK) raise "type not set" for the
        TRANSPORT properties -- conductivity and viscosity -- while supplying
        every thermodynamic one. Rather than forcing the whole calculation onto
        HEOS, each property is taken from the most appropriate source: PR keeps
        the thermodynamics (fugacity, enthalpy, Cp, density) that the model is
        specified with, and only the transport properties fall back to HEOS.
        With eos="HEOS" the primary backend answers everything and these states
        are never created.

        The states are built lazily and reused, since this path costs one extra
        flash per node and is only reached when the overall heat-transfer
        coefficient is being computed.
        """
        if self._fb_states is None:
            fluid_string = "&".join(self.components)
            self._fb_states = [AbstractState("HEOS", fluid_string)
                               for _ in range(self.NStates)]
        st = self._fb_states[k]
        st.set_mole_fractions(self.Z[k])
        self.safe_update_gas(st, self.P[k], self.T[k])
        return st

    def update_state(self, k):
        """
        Update thermodynamic state k and store properties.
        """

        st = self.states[k]

        P = self.P[k]
        T = self.T[k]

        # ==========================================================
        # Update composition
        # ==========================================================
        # Only when Z changed since the last full update (04-Oct-2026, code
        # review C7): `_comp_dirty` existed but was never read, so the energy
        # Newton, which only moves T, re-issued set_mole_fractions on every node
        # of every residual evaluation.
        if self._comp_dirty:
            st.set_mole_fractions(self.Z[k])

        # ==========================================================
        # Thermodynamic update
        # ==========================================================
        self.safe_update_gas(st, P, T)

        # if k == 0:

        #     print("------------------------------------------------")
        #     print("OBJECT")
        #     print("id =", id(st))

        #     print("P input =", P)
        #     print("T input =", T)

        #     print("P CP =", st.p())
        #     print("T CP =", st.T())

        #     print("Z =", st.get_mole_fractions())

        #     for i, comp in enumerate(self.components):

        #         print(
        #             comp,
        #             st.fugacity(i),
        #             st.fugacity_coefficient(i)
        #         )

        #     print("EOS =", self.eos)

        # ==========================================================
        # Component properties
        # ==========================================================
        ncomp = len(self.components)
        fugacity = np.zeros(ncomp)
        fugacity_coefficient = np.zeros(ncomp)
        for i in range(ncomp):
            fugacity[i] = st.fugacity(i)
            if self.want_fugacity:
                fugacity_coefficient[i] = st.fugacity_coefficient(i)

        # ==========================================================
        # Store properties
        # ==========================================================
        # Honour self.bulk_props via _BULK_GETTERS.
        #
        # This block used to hardcode two dictionaries, one per EOS, with every
        # entry except hmolar COMMENTED OUT in the PR branch -- so `bulk_props`,
        # which the constructor accepts and stores, was dead configuration and
        # PR silently produced only the enthalpy. Two consequences, both real:
        # UCalculation raised KeyError('conductivity') the moment it was
        # activated, and the energy Jacobian's `.get("cpmolar", 30.0)` always hit
        # its default, using a hardcoded Cp while claiming an exact one.
        #
        # Note PR genuinely cannot supply the TRANSPORT properties: CoolProp
        # raises "type not set" for conductivity and viscosity on the cubic
        # backends. Those are recorded as unavailable rather than silently
        # skipped, so a consumer can report it clearly instead of failing deep in
        # a solver with a KeyError.
        bulk = {}
        _need_fb = []
        for _name in self.bulk_props:
            _getter = _BULK_GETTERS.get(_name)
            if _getter is None:
                continue
            try:
                bulk[_name] = _getter(st)
            except Exception:
                _need_fb.append(_name)

        if _need_fb:
            # Whatever the primary backend could not give, take from HEOS.
            try:
                _fb = self._fallback_state(k)
            except Exception:
                _fb = None
            for _name in _need_fb:
                if _fb is None:
                    self.unavailable_props.add(_name)
                    continue
                try:
                    bulk[_name] = _BULK_GETTERS[_name](_fb)
                except Exception:
                    self.unavailable_props.add(_name)

        # External transport supplier, if the caller installed one. Runs AFTER
        # the loop above so it wins over the backend: a caller that leaves
        # "viscosity"/"conductivity" in bulk_props gets the tabulated value,
        # not two different answers depending on which branch ran.
        if self.transport_source is not None:
            bulk["viscosity"] = self.transport_source.viscosity(
                self.P[k], self.T[k], self.Z[k])
            bulk["conductivity"] = self.transport_source.conductivity(
                self.P[k], self.T[k], self.Z[k])
            self.unavailable_props.discard("viscosity")
            self.unavailable_props.discard("conductivity")

        comp = {"fugacity": fugacity}
        if self.want_fugacity:
            comp["fugacity_coefficient"] = fugacity_coefficient

        self.props[k] = {"bulk": bulk, "components": comp}

    def update_all(self):
        """
        Update all thermodynamic states.
        """
        for k in range(self.NStates):
            self.update_state(k)
        self._comp_dirty = False

    # ==============================================================
    # GET PROPERTIES
    # ==============================================================
    def get_properties(self, k):
        """
        Return stored properties.
        Requires update_all() beforehand.
        """

        return self.props[k]


    # ==============================================================
    # PHASE STABILITY
    # ==============================================================
    def single_phase_at(self, T_eval, nodes=None):
        """Phase-stability test: is the mixture single-phase at (T_eval, P, Z)?

        Returns (ok, Q) with one entry per evaluated node; entries for nodes that
        were not evaluated are True / NaN.

        WHY THIS AND NOT dew_temperature(). The design condition is
        T >= T_dew + approach, which is EXACTLY equivalent to "the mixture is
        still single-phase at T - approach". That is a stability question, not a
        root-finding one. `dew_temperature()` solves PQ with Q = 1, i.e. it
        searches for a root ON the phase boundary, where the flash is at its
        least reliable: on the CO2/CH4/N2 retentate compositions of scenario S0 it
        returns 476 K at one node and raises at two others, while the correct dew
        temperatures fall smoothly from 206 K to 196 K. A PT flash at those same
        states answers correctly every time.

        Cost is self-regulating: ~0.8 ms per node far from the phase boundary,
        ~9 ms close to it -- expensive only where the constraint can actually bind.

        Parameters
        ----------
        T_eval : scalar or (NStates,) array -- temperature at which to test.
        nodes  : optional iterable of node indices to evaluate (default: all).
        """
        import CoolProp
        from CoolProp.CoolProp import AbstractState

        T_eval = np.broadcast_to(np.asarray(T_eval, dtype=float),
                                 (self.NStates,))
        idx = range(self.NStates) if nodes is None else list(nodes)

        ok = np.ones(self.NStates, dtype=bool)
        Q = np.full(self.NStates, np.nan)
        fluid_string = "&".join(self.components)

        for k in idx:
            Zk = np.asarray(self.Z[k], dtype=float).copy()
            Zk[Zk < 1e-16] = 1e-16
            Zk = Zk / np.sum(Zk)
            st = AbstractState(self.eos, fluid_string)
            st.set_mole_fractions(list(Zk))
            try:
                st.update(CoolProp.PT_INPUTS, float(self.P[k]), float(T_eval[k]))
                q = st.Q()
            except Exception:
                # A PT flash that cannot be resolved is NOT evidence of
                # feasibility. Report it as a failure so the caller can decide,
                # instead of silently passing as the old NaN path did.
                ok[k] = False
                Q[k] = np.nan
                continue
            Q[k] = q
            # CoolProp returns Q = -1 for a single-phase state; 0 <= Q <= 1 is
            # two-phase (Q = 1 means exactly on the dew line, i.e. no margin).
            ok[k] = (q < 0.0) or (q > 1.0)

        return ok, Q

    # ==============================================================
    # DEW TEMPERATURES
    # ==============================================================
    def dew_temperature(self):
        """
        Dew point temperatures [K]

        DEPRECATED for constraint evaluation -- use single_phase_at(). This
        routine root-finds on the phase boundary (PQ with Q = 1) and accepts
        whatever the first non-raising attempt returns, with no plausibility
        check, so it can return values far above the mixture critical temperature
        or below every triple point. Retained only for reporting.
        """

        fluid_string = "&".join(self.components)
        Tdew = np.full(self.NStates, np.nan)
        n_failed = 0

        for k in range(self.NStates):

            # ==========================================================
            # Temporary state
            # ==========================================================
            st = AbstractState(self.eos, fluid_string)

            # ==========================================================
            # Safe composition
            # ==========================================================
            Zk = np.array(self.Z[k], dtype=float)
            Zk[Zk < 1e-16] = 1e-16
            Zk = Zk / np.sum(Zk)
            st.set_mole_fractions(Zk)

            # ==========================================================
            # Pressure
            # ==========================================================
            P = self.P[k]

            # ==========================================================
            # Robust dew calculation
            # ==========================================================
            attempts = [

                P,

                P * 0.999,

                P * 1.001,

                P * 0.99,

                P * 1.01,

                P * 0.97,

                P * 1.03,

            ]

            success = False

            for P_try in attempts:

                try:

                    st.update(
                        CoolProp.PQ_INPUTS,
                        P_try,
                        1.0
                    )

                    T_try = st.T()

                    # PLAUSIBILITY GATE. The flash can converge to a spurious
                    # root and report success: on the CO2/CH4/N2 retentate of
                    # scenario S0 it returned 476 K at one node (above the
                    # critical temperature of every component present) and values
                    # of 6 K and 21 K at others (below every triple point). A
                    # mixture dew temperature must lie between the lowest triple
                    # point and the highest critical temperature of its
                    # components -- a cheap and rigorous bound. Anything outside
                    # is a numerical artefact and is discarded as NaN rather than
                    # reported as a temperature.
                    if not (self._T_dew_lo <= T_try <= self._T_dew_hi):
                        continue

                    Tdew[k] = T_try

                    success = True

                    break

                except Exception:

                    pass

            if not success:
                n_failed += 1

        if n_failed:
            # One summary line, not one per node: on scenarios whose operating
            # pressure sits near or above the mixture cricondenbar the dew point
            # simply does not exist and every node "fails", which would print a
            # line per node per candidate and flood the run log.
            print(
                f"[INFO] Dew point unresolved at {n_failed}/{self.NStates} nodes "
                f"(P ~ {float(np.mean(self.P)):.4g} Pa) -> reported as NaN. "
                f"This is a REPORTING value only; feasibility is decided by the "
                f"phase-stability test, not by these numbers."
            )

        return Tdew

    @property
    def _T_dew_bounds(self):
        """(lowest triple point, highest critical temperature) of the components."""
        cached = getattr(self, "_Tdew_bounds_cache", None)
        if cached is not None:
            return cached
        from CoolProp.CoolProp import PropsSI
        lo, hi = [], []
        for c in self.components:
            try:
                lo.append(PropsSI("Ttriple", c))
            except Exception:
                pass
            try:
                hi.append(PropsSI("Tcrit", c))
            except Exception:
                pass
        bounds = (min(lo) if lo else 0.0, max(hi) if hi else float("inf"))
        self._Tdew_bounds_cache = bounds
        return bounds

    @property
    def _T_dew_lo(self):
        return self._T_dew_bounds[0]

    @property
    def _T_dew_hi(self):
        return self._T_dew_bounds[1]






