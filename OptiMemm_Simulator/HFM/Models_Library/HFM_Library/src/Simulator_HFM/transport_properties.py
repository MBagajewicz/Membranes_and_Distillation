#region Title: TransportTable
# Nature: Transport properties of the mixture, tabulated per scenario
# Methodology: mixing rule over pure components + correction interpolated in (P, T, x_k)
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#  0.0       18-Sep-2026    João Tupinambá                 Proposed. Mixture viscosity and conductivity by a mixing
#                                                          rule over the pure components at 1 bar and feed T,
#                                                          corrected by a factor tabulated in (P, T, x_key) built ONCE
#                                                          per scenario. Replaces the frozen MU vector in the pressure
#                                                          drop and the CoolProp conductivity/viscosity calls in
#                                                          UCalculation. SS3bs, SS3bt
#  0.1       16-Oct-2026    João Tupinambá                 Conductivity: Wassiljewa-Mason-Saxena with the Wilke phi
#                                                          instead of the Herning-Zipperer weighting, and Chung
#                                                          instead of Eucken for the pure component without a CoolProp
#                                                          model (decision of 02-Oct). SS3db, SS3dc
##################################################################################################################
#endregion
"""Transport properties of the mixture, accurate enough and cheap.

THE PROBLEM

Until 18-Sep-2026 the simulator had THREE viscosities: the pressure drop used Herning-Zipperer over the scenario `MU`
vector (pure components at 1 bar and feed T, frozen in pressure AND temperature); `UCalculation` asked CoolProp for the
mixture viscosity at the local (T, P, Z), exact and expensive; the Reynolds cuts used the frozen vector. Measured end to
end on five optima against exact physics (SS3bt), the frozen model erred up to 2.26% in x_R,k (S5) and up to 17.9% in
the retentate pressure drop (S2).

WHAT THIS CLASS DOES

    mu(node) = mixing_rule(x_node, mu_pure) * f(P_node, T_node, x_key_node)
     k(node) = mixing_rule(x_node,  k_pure) * g(P_node, T_node, x_key_node)

Viscosity: Herning-Zipperer. Conductivity (since 16-Oct-2026, author's decision, SS3dc): Wassiljewa-Mason-Saxena with
the Wilke phi, and Chung for the pure component without a CoolProp model (`mixture_conductivity`). The factors f and g
are tabulated ONCE per scenario against CoolProp and interpolated trilinearly: the mixing rule carries the strong
composition dependence, the table the rest (mostly pressure and temperature). With `'VISCOSITY_MODEL': 'CE-TRAPP'`
(01-Oct-2026, SS3ce), f is built against `mixture_viscosity` instead of the CoolProp mixture viscosity (a geometric
mean that CoolProp itself flags as "highly approximate"); the default stays 'CoolProp'.

MEASURED in the production code, end to end, at the reported optima, against CoolProp at the (P, T, Z) of each node:

    scenario  x_R,k before  x_R,k table   dP before   dP table
    S0          +0.590%       +0.036%      - 3.26%      +0.36%
    S1          +0.690%       +0.082%      -11.27%      +0.20%
    S2          +1.253%       +0.178%      -17.92%      -0.11%
    S4          +0.116%       +0.054%      -11.79%      +0.20%
    S5          +2.262%       +0.112%      - 9.41%      -0.04%

It is also faster (S0 0.440 -> 0.157 s, S2 0.875 -> 0.206 s per candidate with 'U': None); building costs 270-520 ms
once per scenario. Tabulating the conductivity too gives the same accuracy at half the cost: an error of 0.8-3.5% in k
does not reach the result, because k enters U, which moves the temperature by less than 1% (SS3bm).

H2S. CoolProp has no conductivity model for H2S, and the mixture call fails too with H2S present. In S3 the viscosity
is tabulated normally (79% of the grid nodes accepted, factor in [0.514, 1.164]; the rejected 21% are near-pure CO2
close to the critical point, never visited), but the conductivity factor is 1.0 on the whole grid: the S3 conductivity
is the raw Wassiljewa-Mason-Saxena rule with Chung for H2S, without pressure correction. Worse than in the other
scenarios, better than the alternative (S3 not running with 'U': None), and it does not reach the result.

ENVELOPE. The table never extrapolates. A node outside makes it widen and rebuild (`_ensure`) instead of guessing or
raising: an exception would mark the candidate UNRESOLVED, which the Set Trimming certificate does not admit. Measured
on 120 real candidates of S0, S2 and S5: zero expansions, 33-42 K of margin below. The counter `expansions` makes the
event visible.

REYNOLDS CUTS. Their proofs assume the largest pure viscosity bounds the mixture viscosity, true for Herning-Zipperer but
not for HZ times a factor up to 2.099 (S2). Since 18-Sep (SS3bw) `_mu_dos_cortes` in Constraints_and_OF_HFM scales the
pure vector by the table factor (exact in the shell at the inlet node, a bound in the bore up to MAX_P_PERM), so both
proofs hold with the table on. Full original text of this docstring: SIMULATOR_CHANGELOG SS3ed.
"""
import bisect
from typing import Sequence

import numpy as np

# Names CoolProp recognises, for the aliases used in the scenarios.
ALIASES = {
    'CO2': 'CarbonDioxide', 'CH4': 'Methane', 'N2': 'Nitrogen',
    'H2S': 'HydrogenSulfide', 'C2H6': 'Ethane', 'C3H8': 'Propane',
}

# Table resolution. Measured: with 8 x 8 x 6 the residual is 0.1-0.5% of the final result; more points do not improve
# what matters and only make the build more expensive.
N_P, N_T, N_X = 8, 8, 6

# What the viscosity factor is built against (SS3ce):
#   'CoolProp' -- the CoolProp mixture viscosity (default; what the article runs used);
#   'CE-TRAPP' -- `mixture_viscosity`: Chapman-Enskog with the interactions of Bzowski et al. (1990) + residual by
#                 corresponding states with methane as reference.
MU_MODELS = ('CoolProp', 'CE-TRAPP')

# Tables already built, by scenario signature: building one costs a CoolProp sweep, and every candidate of the
# scenario uses the same one. Process cache; kept global in the review of 24-Nov (item 13, 28-Nov-2026).
_CACHE = {}


def _canonical(name: str) -> str:
    """CoolProp name of a component alias."""
    return ALIASES.get(name, name)


def _mixture(x, values, M):
    """Mixing rule in the Herning-Zipperer form: weights x_i sqrt(M_i).

    For the viscosity. The conductivity uses Wassiljewa-Mason-Saxena (16-Oct-2026). Absent components (x = 0) or
    components without a pure value are left out.
    """
    x = np.asarray(x, dtype=float)
    v = np.asarray(values, dtype=float)
    good = np.isfinite(v) & (x > 0)
    if not np.any(good):
        return float('nan')
    root = np.sqrt(np.asarray(M, dtype=float))
    return float(np.sum(x[good] * v[good] * root[good])
                 / np.sum(x[good] * root[good]))


def _are(f):
    """Did the factor come from a sensible flash?

    Not a physics model but a detector of broken flashes. The factor corrects the dilute mixing rule to the real
    density, and that correction is an INCREASE (pressure up, viscosity up). Below 0.5 means rarefied-gas viscosity
    where there is dense gas, which only happens when CoolProp returned a metastable vapour root: in S3,
    `specify_phase(gas)` on near-pure CO2 at 58.6 bar and 289.6 K, inside the saturation envelope (Tc = 304.1 K,
    Pc = 73.8 bar), gave a factor of 0.22. In the five scenarios without H2S this test never fires: the measured
    ranges are [0.826, 2.099] for mu and [0.828, 2.635] for k.
    """
    return np.isfinite(f) and 0.5 <= f <= 5.0


def _fill(F, ok):
    """Fill the untabulated nodes with the nearest tabulated neighbour in x.

    Leaving 1.0 in the holes would be worse than the error they stand for: 1.0 means "raw mixing rule, no correction",
    and a 1.0 next to a 2.6 creates an artificial step that the trilinear interpolation spreads to the GOOD neighbours.
    The sweep is only in x because that is where the holes appear (pure key component), not in P or T.
    """
    NPp, NTt, NXx = F.shape
    for i in range(NPp):
        for j in range(NTt):
            good = np.flatnonzero(ok[i, j])
            if good.size == 0:
                continue                  # whole line without data: stays 1.0
            for l in range(NXx):
                if not ok[i, j, l]:
                    F[i, j, l] = F[i, j, good[np.argmin(np.abs(good - l))]]


def _locate_scalar(grade, v):
    """`TransportTable._locate` for a float known to be inside the grid (a list): the same index as
    `np.searchsorted` (bisect_left), the same division and the same clipping to [0, 1], without numpy."""
    i = min(max(bisect.bisect_left(grade, v) - 1, 0), len(grade) - 2)
    d = (v - grade[i]) / (grade[i + 1] - grade[i]) if grade[i + 1] != grade[i] else 0.0
    return i, min(max(d, 0.0), 1.0)


class OutsideEnvelope(ValueError):
    """A node fell outside the table. Extrapolating would be inventing physics."""


class TransportTable:
    """Mixture viscosity and conductivity, per scenario."""

    def __init__(self, comp_names: Sequence[str], M, T_feed: float,
                 P_min: float, P_max: float, T_min: float, T_max: float,
                 x_key_idx: int, x_feed, mu_pure=None, k_pure=None,
                 mu_model: str = 'CoolProp'):
        """Build the table for one scenario: pure components at 1 bar and feed T, factors on the (P, T, x_key) grid."""
        import CoolProp.CoolProp as CP


        if mu_model not in MU_MODELS:
            raise ValueError(f"VISCOSITY_MODEL = {mu_model!r}; validos: {MU_MODELS}")
        self.mu_model = mu_model
        self.comp_names = list(comp_names)
        self.M = np.asarray(M, dtype=float)
        self.ki = int(x_key_idx)
        x_feed = np.asarray(x_feed, dtype=float)

        # Pure-component vectors at 1 bar and feed T. The viscosity one is the scenario `MU` when given, the same number
        # as in the article's data table, so the source stays auditable in the scenario, not in the code.
        if mu_pure is None:
            mu = []
            for c in self.comp_names:
                try:
                    mu.append(CP.PropsSI('V', 'T', T_feed, 'P', 1e5, _canonical(c)))
                except Exception:
                    mu.append(float('nan'))
            mu_pure = mu
        self.mu_pure = np.asarray(mu_pure, dtype=float)

        if k_pure is None:
            kk = []
            for i, c in enumerate(self.comp_names):
                try:
                    kk.append(CP.PropsSI('L', 'T', T_feed, 'P', 1e5, _canonical(c)))
                except Exception:
                    # No conductivity model in CoolProp (H2S): Chung, with the scenario viscosity.
                    from .mixture_conductivity import chung_from_coolprop
                    try:
                        kk.append(chung_from_coolprop(_canonical(c), T_feed, self.mu_pure[i]))
                    except Exception:
                        kk.append(float('nan'))
            k_pure = kk
        self.k_pure = np.asarray(k_pure, dtype=float)

        self.x_feed = x_feed
        self.expansions = 0
        self.gP = np.linspace(float(P_min), float(P_max), N_P)
        self.gT = np.linspace(float(T_min), float(T_max), N_T)
        self.gX = np.linspace(0.0, 1.0, N_X)
        self._build()

    # ------------------------------------------------------------------
    def _build(self):
        """Evaluate the factors on the current grid. Re-runnable: this is what lets the envelope widen without
        rebuilding the object (see `_ensure`)."""
        import CoolProp
        from CoolProp.CoolProp import AbstractState

        x_feed = self.x_feed
        mix_state = AbstractState('HEOS', '&'.join(
            _canonical(c) for c in self.comp_names))
        mix_state.specify_phase(CoolProp.iphase_gas)

        # Sized by the current grid, which can have more than N_P x N_T x N_X nodes after a widening (`_ensure`).
        shape_id = (len(self.gP), len(self.gT), len(self.gX))
        self.Fmu = np.ones(shape_id)
        self.Fk = np.ones(shape_id)
        # Which grid nodes were actually tabulated. The others are filled later from the neighbour in x, NEVER left at
        # the raw 1.0 (see `_fill`).
        okmu = np.zeros(shape_id, dtype=bool)
        okk = np.zeros(shape_id, dtype=bool)
        for i, P in enumerate(self.gP):
            for j, T in enumerate(self.gT):
                for l, X in enumerate(self.gX):
                    z = x_feed.copy()
                    z[self.ki] = X
                    s = z.sum()
                    if s <= 0:
                        continue
                    z = z / s
                    try:
                        zz = np.maximum(z, 1e-16)
                        mix_state.set_mole_fractions(list(zz / zz.sum()))
                        mix_state.update(CoolProp.PT_INPUTS, float(P), float(T))
                    except Exception:
                        continue

                    # THE CONDENSED CORNER. The grid is a Cartesian product, so it holds states the simulator never
                    # visits; the worst is the pure key component at feed pressure and the bottom of the temperature
                    # range (S3: CO2 at 258 K and 100 bar, a LIQUID; `specify_phase(gas)` does not stop CoolProp
                    # returning the liquid viscosity, factor 32.4). No simulator node is there (feasibility requires
                    # gas at every node, which the dew test guarantees), so the point is marked untabulated and filled
                    # from the neighbour. Criterion: Z = P/(rho R T); dense gas at 100 bar has Z ~ 0.7-0.85, liquid
                    # CO2 there Z ~ 0.1.
                    try:
                        Zc = float(P) / (mix_state.rhomolar() * 8.31446261815324
                                         * float(T))
                    except Exception:
                        Zc = float('nan')
                    if not np.isfinite(Zc) or Zc < 0.30:
                        continue

                    # One property per block, on purpose: with both in the same `try`, the H2S conductivity (which
                    # CoolProp lacks) also dropped the viscosity, and S3 lost its whole pressure correction.
                    try:
                        if self.mu_model == 'CE-TRAPP':
                            from .mixture_viscosity import mix_viscosity
                            mu_real = mix_viscosity(self.comp_names, z, float(T),
                                                  mix_state.rhomolar())[0]
                        else:
                            mu_real = mix_state.viscosity()
                        mb = _mixture(z, self.mu_pure, self.M)
                        if mb and np.isfinite(mb) and _are(mu_real / mb):
                            self.Fmu[i, j, l] = mu_real / mb
                            okmu[i, j, l] = True
                    except Exception:
                        pass
                    try:
                        k_real = mix_state.conductivity()
                        kb = self._k_base(z)
                        if kb and np.isfinite(kb) and _are(k_real / kb):
                            self.Fk[i, j, l] = k_real / kb
                            okk[i, j, l] = True
                    except Exception:
                        pass

        _fill(self.Fmu, okmu)
        _fill(self.Fk, okk)
        self.coverage_mu = float(okmu.mean())
        self.coverage_k = float(okk.mean())

    # ------------------------------------------------------------------
    # AUTOMATIC WIDENING OF THE ENVELOPE
    #
    # The initial envelope is generous (120 real candidates of S0, S2 and S5: 33-42 K of margin below, pressure never
    # near the edge), but generous is not proven, and in an enumeration of 978 thousand candidates a OutsideEnvelope would
    # mark a candidate UNRESOLVED, which the Set Trimming certificate does not admit. So the table widens and rebuilds
    # (270-520 ms, once), and the counter `expansions` makes it visible. This is NOT extrapolation: what was outside
    # becomes inside and is evaluated against CoolProp like the rest.
    # ------------------------------------------------------------------
    def _ensure(self, P, T, X):
        """Widen the grid and rebuild when (P, T, X) falls outside it (see AUTOMATIC WIDENING)."""
        P = np.atleast_1d(np.asarray(P, dtype=float))
        T = np.atleast_1d(np.asarray(T, dtype=float))
        X = np.atleast_1d(np.asarray(X, dtype=float))
        new = False
        for grade, v, name in ((self.gP, P, 'gP'), (self.gT, T, 'gT'),
                               (self.gX, X, 'gX')):
            fin = v[np.isfinite(v)]
            if fin.size == 0:
                continue
            lo, hi = float(fin.min()), float(fin.max())
            if lo < grade[0] or hi > grade[-1]:
                # 20% of the range beyond what was asked, so that nodes walking outward do not rebuild at every step.
                interval = max(grade[-1] - grade[0], 1e-12)
                new_lo = min(grade[0], lo - 0.2 * interval)
                new_hi = max(grade[-1], hi + 0.2 * interval)
                if name == 'gX':          # a mole fraction does not exist outside [0, 1]
                    new_lo, new_hi = max(new_lo, 0.0), min(new_hi, 1.0)
                # Nodes are ADDED outward with the spacing of the grid; the old nodes stay where they are (30-Nov-2026,
                # Fase 3 of the general review, SIMULATOR_CHANGELOG SS3el). Until then the grid was rebuilt with the
                # same number of nodes over the wider range, so it became coarser, and as the table lives in the
                # per-scenario cache every later candidate was interpolated on that coarser grid: the result of a
                # candidate depended on the candidates run before it.
                h = float(grade[1] - grade[0])
                below = int(np.ceil(max(grade[0] - new_lo, 0.0) / h - 1e-9))
                above = int(np.ceil(max(new_hi - grade[-1], 0.0) / h - 1e-9))
                if below == 0 and above == 0:
                    continue
                setattr(self, name, np.concatenate([grade[0] - h * np.arange(below, 0, -1), grade,
                                                    grade[-1] + h * np.arange(1, above + 1)]))
                new = True
        if new:
            self.expansions += 1
            self._build()

    def _locate(self, grade, value, name):
        """Interval index and interpolation weight of `value` on `grade` (arrays); widens through `_ensure`."""
        v = float(value)
        if not np.isfinite(v) or v < grade[0] or v > grade[-1]:
            raise OutsideEnvelope(
                f"{name} = {v:.6g} outside the tabulated envelope "
                f"[{grade[0]:.6g}, {grade[-1]:.6g}]. Extrapolating here would "
                f"invent physics; widen the envelope of the scenario.")
        i = int(np.clip(np.searchsorted(grade, v) - 1, 0, len(grade) - 2))
        d = (v - grade[i]) / (grade[i + 1] - grade[i]) \
            if grade[i + 1] != grade[i] else 0.0
        return i, float(np.clip(d, 0.0, 1.0))

    # ------------------------------------------------------------------
    # SCALAR LOOKUP WITHOUT NUMPY (25-Nov-2026, SS3dy; item 1 of the review of 24-Nov, tools/revisao_codigo_24nov/).
    #
    # U and the nodal properties ask for the factor one point at a time, about 1,800 times per simulation. On the general
    # path each lookup goes through `np.atleast_1d`, `np.clip` and `np.searchsorted` on loose numbers, which was almost
    # half the time of a simulation at the S0 optimum. Inside the grid the computation is the same, in the same order,
    # with Python floats and the same `np.searchsorted` index (bisect_left): bit for bit the general path. Outside the
    # grid, or with a non-finite value, the general path applies (it widens the grid or raises OutsideEnvelope).
    # ------------------------------------------------------------------
    def _factor(self, qual, P, T, X):
        """Trilinear factor ('mu' or 'k') at one (P, T, X); scalar path inside the grid, else `_general_factor`."""
        try:
            p, t, x = float(P), float(T), float(X)
        except (TypeError, ValueError):
            return self._general_factor(qual, P, T, X)
        lP, lT, lX = self._grids_as_lists()
        if not (lP[0] <= p <= lP[-1] and lT[0] <= t <= lT[-1] and lX[0] <= x <= lX[-1]):
            return self._general_factor(qual, P, T, X)
        F = self.Fmu if qual == 'mu' else self.Fk
        i, a = _locate_scalar(lP, p)
        j, b = _locate_scalar(lT, t)
        l, c = _locate_scalar(lX, x)
        output = 0.0
        for di, wi in ((0, 1 - a), (1, a)):
            for dj, wj in ((0, 1 - b), (1, b)):
                for dl, wl in ((0, 1 - c), (1, c)):
                    output += wi * wj * wl * F[i + di, j + dj, l + dl]
        return output

    def _grids_as_lists(self):
        """The three grids as Python lists. Rebuilt when `_ensure` replaces a grid (it replaces the array, not its
        content), hence the check by identity."""
        c = getattr(self, '_lists', None)
        if c is None or c[0] is not self.gP or c[1] is not self.gT or c[2] is not self.gX:
            c = (self.gP, self.gT, self.gX,
                 [float(v) for v in self.gP], [float(v) for v in self.gT], [float(v) for v in self.gX])
            self._lists = c
        return c[3], c[4], c[5]

    def _general_factor(self, qual, P, T, X):
        """The usual path: arrays or scalars, outside the grid included (widens or raises OutsideEnvelope)."""
        # The name, not the array: `_build` replaces `Fmu` and `Fk`, so a reference taken before a widening would point
        # to the old table.
        self._ensure(P, T, X)
        F = self.Fmu if qual == 'mu' else self.Fk
        i, a = self._locate(self.gP, P, 'P')
        j, b = self._locate(self.gT, T, 'T')
        l, c = self._locate(self.gX, X, 'x_key')
        output = 0.0
        for di, wi in ((0, 1 - a), (1, a)):
            for dj, wj in ((0, 1 - b), (1, b)):
                for dl, wl in ((0, 1 - c), (1, c)):
                    output += wi * wj * wl * F[i + di, j + dj, l + dl]
        return output

    def mix_viscosity(self, P, T, Z):
        """Mixture viscosity at one node [Pa s]."""
        Z = np.asarray(Z, dtype=float)
        return _mixture(Z, self.mu_pure, self.M) * self._factor(
            'mu', P, T, float(Z[self.ki]))

    def _k_base(self, z):
        """Dilute-gas conductivity of the mixture (Wassiljewa-Mason-Saxena) over the pure components at feed T."""
        from .mixture_conductivity import wassiljewa_mason_saxena
        return wassiljewa_mason_saxena(z, self.k_pure, self.mu_pure, self.M)

    def mix_conductivity(self, P, T, Z):
        """Mixture conductivity at one node [W/(m K)]."""
        Z = np.asarray(Z, dtype=float)
        return self._k_base(Z) * self._factor(
            'k', P, T, float(Z[self.ki]))

    # ------------------------------------------------------------------
    # All nodes at once, for the pressure drop: the pressure recursion is sequential in Python and one call per node
    # was a hotspot (see `viscR_all` in pressure_drop.py). The result is identical to the scalar loop.
    # ------------------------------------------------------------------
    def _locate_vec(self, grade, v, name):
        """Vectorized `_locate` over all nodes."""
        v = np.asarray(v, dtype=float)
        if not np.all(np.isfinite(v)) or v.min() < grade[0] or v.max() > grade[-1]:
            bad = v[(~np.isfinite(v)) | (v < grade[0]) | (v > grade[-1])]
            raise OutsideEnvelope(
                f"{name} = {bad[:3]} outside the tabulated envelope "
                f"[{grade[0]:.6g}, {grade[-1]:.6g}]. Extrapolating here would "
                f"invent physics; widen the envelope of the scenario.")
        i = np.clip(np.searchsorted(grade, v) - 1, 0, len(grade) - 2)
        d = (v - grade[i]) / (grade[i + 1] - grade[i])
        return i, np.clip(d, 0.0, 1.0)

    def _factor_vec(self, qual, P, T, X):
        """Vectorized `_factor` over all nodes."""
        self._ensure(P, T, X)
        F = self.Fmu if qual == 'mu' else self.Fk
        i, a = self._locate_vec(self.gP, P, 'P')
        j, b = self._locate_vec(self.gT, T, 'T')
        l, c = self._locate_vec(self.gX, X, 'x_key')
        output = np.zeros(np.shape(i), dtype=float)
        for di, wi in ((0, 1 - a), (1, a)):
            for dj, wj in ((0, 1 - b), (1, b)):
                for dl, wl in ((0, 1 - c), (1, c)):
                    output += wi * wj * wl * F[i + di, j + dj, l + dl]
        return output

    def _mixture_vec(self, Z, values):
        """Vectorized Herning-Zipperer mixing rule over all nodes."""
        Z = np.asarray(Z, dtype=float)
        v = np.asarray(values, dtype=float)
        good = np.isfinite(v)
        root = np.sqrt(self.M)
        weight = Z[:, good] * root[good]
        return (weight * v[good]).sum(axis=1) / np.maximum(weight.sum(axis=1), 1e-300)

    # English names required by the `transport_source` of MixPropertiesCoolPropHEOS (Common_Library).
    def viscosity(self, P, T, Z):
        """English alias of `mix_viscosity`, for the Common_Library transport_source."""
        return self.mix_viscosity(P, T, Z)

    def conductivity(self, P, T, Z):
        """English alias of `mix_conductivity`, for the Common_Library transport_source."""
        return self.mix_conductivity(P, T, Z)

    def viscosity_nodes(self, P, T, Z):
        """Viscosity of all nodes at once [Pa s]; P, T: (n,), Z: (n, nc)."""
        Z = np.asarray(Z, dtype=float)
        s = np.maximum(Z.sum(axis=1), 1e-300)
        Y = Z / s[:, None]
        return self._mixture_vec(Y, self.mu_pure) * self._factor_vec(
            'mu', P, T, Y[:, self.ki])


def recorded_expansions():
    """Widenings of every table built in this process, {scenario signature: count}; written at the end of a run log
    (Main_Design*.py), so that a run in which the envelope had to widen is visible (Fase 3 of the general review)."""
    return {k: t.expansions for k, t in _CACHE.items()}


def scenario_table(m_p):
    """Return the table of the scenario, building it the first time.

    The cache is per scenario signature, not per candidate: building costs 200-500 ms and cannot enter the enumeration
    loop.
    """
    comps = list(m_p['COMPONENTS'])
    x_feed = np.asarray(m_p['comp_f'], dtype=float)
    key = np.atleast_1d(m_p['KEY_COMPONENT_COMP_RET'])[0]
    ki = comps.index(key)
    T_feed = float(m_p['T'])
    P_feed = float(m_p['P_Feed'])
    P_perm = float(m_p['P_Permeate'])

    mu_scenario = m_p.get('MU', None)
    mu_model = m_p.get('VISCOSITY_MODEL', 'CoolProp')
    signature = (tuple(comps), tuple(np.round(x_feed, 12)), T_feed,
                  P_feed, P_perm, ki, str(m_p.get('EOS', '')),
                  None if mu_scenario is None
                  else tuple(np.round(np.asarray(mu_scenario, dtype=float), 18)),
                  mu_model)
    table = _CACHE.get(signature)
    if table is not None:
        return table

    # Envelope. Pressure: rigorous by construction, the clamps of `_update_pressures` keep the permeate <= P_feed and the
    # retentate above the permeate, so P stays in [P_perm, P_feed] (SS3ay.2). Temperature: measured at the grid extremes
    # it cools 24.6 K in the worst case; T_feed - 45 K covers it with margin; otherwise the lookup widens the table.
    table = TransportTable(
        comp_names=comps, M=m_p['M'], T_feed=T_feed,
        P_min=0.90 * P_perm, P_max=1.05 * P_feed,
        T_min=T_feed - 45.0, T_max=T_feed + 10.0,
        x_key_idx=ki, x_feed=x_feed, mu_pure=mu_scenario, mu_model=mu_model)
    _CACHE[signature] = table
    return table
