#region Title: SimulatorRunHFM
# Nature: Run HFM
# Methodology: Orchestration of the simulator (solver ladder, outer mass/energy loop, results)
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#  0.0       10-May-2026    Diego Gabriel Oliva            Adding fugacity
#  0.0       13-May-2026    Diego Gabriel Oliva            Commented
#  0.0       10-Jun-2026    Qwen                           Type hinting, DRY, constants, docstrings
#  0.1       Jul-2026       João Tupinambá                 Cold candidate ~5-12x faster: inexact inner solve, Anderson
#                                                          on the outer pressure loop, damping ratchet corrected
#  0.2       Jul-2026       João Tupinambá                 Per-candidate time budget (SIM_TIME_BUDGET_S)
#  0.3       24-Aug-2026    João Tupinambá                 Fix properties error caused by changing EOS
#  0.6       17-Sep-2026    João Tupinambá                 phi sanitizing, march_tol on the fugacity modules, lazy dew
#                                                          point (SS3bk, SS3bl, SS3bn)
#  0.7       18-Sep-2026    João Tupinambá                 One transport source for the whole simulator,
#                                                          TRANSPORT_TABLE (SS3bu)
#  0.8       29-Sep-2026    João Tupinambá                 Warm start: feed boundary conditions imposed on the
#                                                          inherited profile (SS3cb)
#  0.9       06-Oct-2026    João Tupinambá                 Permeances matched to the feed by component NAME;
#                                                          heat_transfer_coef = 0 is an adiabatic membrane (SS3cs)
#  1.0       03-Nov-2026    João Tupinambá                 Second order: T_P[N] from the exact sealed-end energy
#                                                          balance, fechamento_ponta = 'balanco' (SS3dj)
#  1.1       28-Nov-2026    João Tupinambá                 _run_impl split into one method per section (SS3ea);
#                                                          comments in English, history in SIMULATOR_CHANGELOG (SS3ec)
##################################################################################################################
#endregion

import numpy as np
from typing import Optional, Any
import copy
from types import SimpleNamespace

# Import mass model components
from .Mass_Balance_HFM.Mass_Balance_Without_Pressure_Drop_HFM import MassBalanceWithoutPressureDropHFM
from .Mass_Balance_HFM.Mass_Balance_With_Fugacity_HFM import MassBalanceWithFugacityHFM
from .Mass_Balance_HFM.Mass_Balance_Solver_HFM import MassBalanceSolverHFM
from .Simulator_Geometry_HFM import (SimulatorGeometryHFM, build_courant_adaptive_mesh,
                                     fixed_ratio_mesh)
from Common.PhysicalProperties.Viscosity.Mixture_Properties import MixtureProperties
from Common.PhysicalProperties.CoolProp.Mix_Properties_CoolProp_HEOS import MixPropertiesCoolPropHEOS

# Import energy model components
from .Energy_Balance_HFM.Energy_Balance_HFM import EnergyBalanceHFM, area_da_celula_por_no
from .Energy_Balance_HFM.Energy_Balance_Solver_HFM import EnergyBalanceSolverHFM
from .Energy_Balance_HFM.U_Calculation import UCalculation

# Import results container
from .Simulator_Results_HFM import SimulatorResultsHFM
from . import Simulation_Deadline as _deadline
from .Simulation_Deadline import SimulationTimeout
# SimulationNotConverged lives in falhas.py since 28-Nov-2026 (item 7), with RungNotConverged; re-exported here.
from .falhas import SimulationNotConverged, RungNotConverged, PermeadoReverso

# Four helpers that were @staticmethods of this class and did not touch self. They moved to their own modules in the
# mechanical split of 10-Sep-2026, with unchanged bodies, and are re-exposed as class attributes below.
from .warm_start import interpolate_warm_start
from .dew_point import dew_stability
from .convergence import classify_outer, passo_adaptativo
from .pressure_drop import update_pressures
from .fugacity import fugacities, get_fugacities
from .thermo_cache import energy_bulk_props, thermo_reuse
from .compositions import get_stream_compositions
from .error_log import log_errored_candidate, write_errored_log
from .hidraulica import perfis_hidraulicos
from .portao import residuos_finais, violacoes

# Import Stream class (used for feed definition)
from Common.Streams.Streams import Stream
from Common.MembraneProperties.Membrane_Permeance import MembranePermeance


class PressureDropInfeasible(SimulationNotConverged):
    """Raised when the momentum equation has no positive-pressure solution on the converged profile: P^2 <= 0 on
    either side (the flow cannot be pushed through the channel), retentate pressure <= 0, or a non-finite pressure.
    Permeate pressure above the feed is only an iterate clamp since 17-Dec-2026 (still active on the converged
    profile, the final gate raises SimulationNotConverged). Until 17-Dec-2026 it was also raised when the retentate fell to or below the local permeate pressure
    (P_R <= P_P in total pressure); that test was removed (task 88, SS3fb): the two channels are not coupled by pressure,
    and the model hypothesis it stood for (permeate flowing to the outlet) is checked as F_P > 0 at the final gate.
    Subclass of SimulationNotConverged so existing enumeration code keeps
    working; run() converts it into results.feasible = False instead of
    propagating.
    """
    pass



def _le(v, nomes):
    """Values of the candidate variables `nomes` (the locals of the former _run_impl). A variable that does not exist
    yet comes out as None: the former code did not read it on that path (28-Nov-2026, item 11)."""
    d = v.__dict__
    return tuple(d.get(n) for n in nomes)


def _guarda(v, loc, nomes):
    """Store in `v` the variables `nomes` that the method defined (the others are left as they were)."""
    for n in nomes:
        if n in loc:
            setattr(v, n, loc[n])


class SimulatorRunHFM:
    """
    Simulator for Hollow Fiber Membrane (HFM) modules.
    Handles mass and energy balances, with optional pressure drop and fugacity calculations.
    """

    # Helpers moved to other files on 10-Sep-2026, still reachable by the old names, so that calls such as
    # `self._dew_stability(...)` and `SimulatorRunHFM._classify_outer(...)` keep working.
    _interpolate_warm_start = staticmethod(interpolate_warm_start)
    _dew_stability = staticmethod(dew_stability)
    _classify_outer = staticmethod(classify_outer)

    # Split step 2. These five touch the simulator, so they became functions whose FIRST parameter is the simulator,
    # assigned here WITHOUT staticmethod: a plain function set as a class attribute is a method, and `self` arrives
    # as the first argument. What each one reads and writes is in its docstring (review of 24-Nov, item 12).
    _update_pressures = update_pressures
    _get_fugacities = get_fugacities
    _fugacities = fugacities
    _energy_bulk_props = energy_bulk_props
    _thermo_reuse = thermo_reuse

    # Split step 3. `_write_errored_log` does not receive the simulator, so it is the only one here with staticmethod.
    _get_stream_compositions = get_stream_compositions
    _log_errored_candidate = log_errored_candidate
    _write_errored_log = staticmethod(write_errored_log)

    # ==========================================
    # CLASS INITIAL CONSTANTS 
    # ==========================================
    # Gas constant R = N_A * k_B (exact since the 2019 SI, CODATA 2018), the same value in the HFM and LMPD
    # libraries (17-Dec-2026, SS3fc). Was 8.314.
    GAS_CONSTANT_R: float = 8.31446261815324
    # Backward membrane flux below this fraction of the inlet flow is round-off and stays out of the energy balance
    # (01-Dec-2026, SS3em). The linear solves leave |M_i| ~ 1e-16 of the flow where a component is exhausted.
    CONTRA_TOL_REL: float = 1e-10
    # Inexact inner solve for Branch 2 (pressure drop only). There is no
    # independent tolerance for the inner mass-balance fixed point: everything
    # below is expressed as a MULTIPLE of `iteration_tolerance` (times the total
    # feed flow, since the inner error is absolute on flows [mol/s]).
    #   FLOOR_FACTOR : tightest inner tolerance, as a multiple of
    #                  iteration_tolerance. < 1 so the inner solve stays inside
    #                  the outer criterion instead of exactly on it.
    #   RELAX_FACTOR : how much LOOSER than iteration_tolerance the inner solve
    #                  may be while the outer error is still large.
    #   FRACTION     : inner tolerance as a fraction of the current outer error.
    # Set INNER_TOL_RELAX_FACTOR = INNER_TOL_FLOOR_FACTOR to disable the
    # relaxation and always solve the inner fixed point to the tight tolerance.
    # PRESSURE_INFEASIBLE_SHORTCUT (declare a candidate pressure-infeasible as soon
    # as one rung ran out of iterations with the pressure clamp active) was removed
    # on 28-Nov-2026 (review of 24-Nov, item 10). It had been off since it was shown
    # unsound: S1, L=0.6, D=0.17, 30 um bore, eps=0.42, PI was rejected after the
    # first rung while the marching rung converges it in 10.7 s. The verdict was a
    # property of the solver, not of the design. The sound replacement is an
    # a-priori certified bound on the frictional drop, never written.

    INNER_TOL_FRACTION: float = 0.1
    INNER_TOL_FLOOR_FACTOR: float = 1e-2
    INNER_TOL_RELAX_FACTOR: float = 1e3
    # Fraction of `iteration_tolerance` used as the marching solver's
    # composition tolerance. Kept safely inside the outer criterion rather than
    # exactly on it, so the marching solve never becomes the factor that limits
    # the outer loop.
    MARCH_TOL_FRACTION: float = 1e-2
    # The Anderson acceleration of the Branch 2 outer loop (OUTER_ANDERSON_DEPTH = 3, OUTER_ANDERSON_MAX_RESTARTS = 2,
    # OUTER_ANDERSON_WARMUP = 8) was removed on 28-Nov-2026 (decision D17, SIMULATOR_CHANGELOG SS3ei). Measured on 246
    # candidates of the 27-Nov runs: same verdicts, about the same number of outer passes, 4 % slower with it.
    # Branch 3 (fugacity + pressure drop) relaxes the pressure with the same
    # alpha as the flows; the undamped update put narrow-bore candidates into a
    # period-2 limit cycle (see the comment at the update itself). The A/B switch
    # BRANCH3_RELAX_PRESSURE was removed on 28-Nov-2026 (review of 24-Nov, item 10).
    VISCOSITY_METHOD: str = "HZ" # HZ or CoolProp
    DEFAULT_EOS: str = "PR" # PR or HEOS
    DEFAULT_HEAT_TRANSFER_COEF: float = 4.0 # [W/(m2 K)]
    SUPPORT_POROSITY: float = 0.5
    K_POLYMER: float = 0.2 # W/(m K)
    ENERGY_CONVERGENCE_TOL: float = 1e-2
    # Initial damping of the temperature update in the mass<->energy outer loop. It was 0.30; the temperature fixed
    # point is strongly contractive (the retentate cools 3-5 K across the module), so a full first step halves the
    # mass-solver calls (8 candidates x 4 repetitions, S0: 971 -> 447 calls, 1.48 -> 0.76 s) with the converged state
    # unchanged to 5.6e-8. The adaptive schedule still halves alpha on any increase of the error. Measurement in
    # SIMULATOR_CHANGELOG SS3ec.
    ENERGY_ALPHA_INIT: float = 1.0

    def __init__(self):
        """Defaults for every flag, physical parameter and solver setting. The scenario overrides them through
        Calculations_HFM_Simulation_Results; geometry, feed and permeance are set before run()."""
        # ---------------------------------------------------------
        # 1. Simulation Flags 
        # ---------------------------------------------------------
        self.energy: bool = True
        self.pressure_drop: bool = False
        self.use_fugacity_and_Z: bool = True  # fugacity driving force + real-gas Z in the pressure drop
        self.calculate_dew_temperature: bool = False
        # Dew-point condition, enforced as a PHASE-STABILITY test (see
        # MixPropertiesCoolPropHEOS.single_phase_at). The condition
        # T >= T_dew + approach is equivalent to "still single-phase at
        # T - approach", which avoids root-finding on the phase boundary.
        self.dew_approach_K: float = 0.0
        # Evaluate the condition on the permeate side as well. The permeate is
        # enriched in the fast, light species, so its dew point sits far below
        # the operating temperature (measured: 170-181 K against ~300 K), and the
        # test is normally redundant there. Default True preserves the previous
        # behaviour; the scenarios switch it off.
        self.check_dew_permeate: bool = True
        self.force_phase: bool = True  #### Not included in general input

        # ---------------------------------------------------------
        # 2. Physical & Geometric Parameters 
        # ---------------------------------------------------------
        self.heat_transfer_coef: float = self.DEFAULT_HEAT_TRANSFER_COEF
        self.geometry: Optional[Any] = None
        self.properties: Optional[Any] = None
        self.permeance: Optional[Any] = None

        # ---------------------------------------------------------
        # 3. Feed & Operating Conditions 
        # ---------------------------------------------------------
        self.feed: Optional[Stream] = None
        self.PPerm: Optional[float] = None
        self.EndRetentatePressure: Optional[float] = None  #### Not included in general input
        self.eospackage: str = self.DEFAULT_EOS            #### Not included in general input

        # ---------------------------------------------------------
        # 4. Solver Parameters 
        # ---------------------------------------------------------
        # Wall-clock budget for ONE simulation, in seconds. None = unlimited.
        # Exceeding it returns feasible=False with timed_out=True (unresolved,
        # NOT proven infeasible) instead of running indefinitely.
        self.time_budget_s = None

        # Transport table of the scenario (Simulator_HFM.transporte), or None. When present, viscosity and
        # conductivity come from it everywhere in the simulator (pressure drop and UCalculation) instead of from two
        # different sources. None keeps the historical behaviour.
        self.transport_table = None
        # 16-Oct-2026: without a table and with U computed, the source of U when a component has no conductivity model
        # in CoolProp (condutividade_parcial). Only U uses it.
        self.transport_fallback = None

        self.iteration_tolerance: float = 1e-8
        self.max_num_iterations: int = 5000
        self.solver_tolerance: float = 1e-8
        self.verbose_least_squares: int = 0

        # ---------------------------------------------------------
        # Axial mesh spacing (see mesh_study/).
        #   "uniform" -> uniform spacing (default; safe across all regimes).
        #   "fixed"   -> geometric mesh, dz_last/dz_first = mesh_ratio, fine at
        #                the inlet where the CO2 front is steep; candidate-
        #                agnostic, ~3-4x fewer cells than uniform at equal
        #                outlet-composition accuracy for low-stage-cut candidates
        #                (can be worse than uniform at high stage cut -- opt-in).
        # ---------------------------------------------------------
        # "fixed" stays (review of 24-Nov, item 10, decided 28-Nov-2026): no scenario uses it, but
        # tools/lmpd_exato_22out/valida_malha_geo.py does.
        self.mesh_type: str = "uniform"
        self.mesh_ratio: float = 40.0

        # Axial scheme (Second-Order branch, 26-Oct-2026; proposal in docs/Proposta_Segunda_Ordem_Simulador_23out.docx,
        # verification in docs/Verificacao_Ordem_Estabilidade_Certificacao_26out.docx, functions in segunda_ordem.py).
        #   "upwind"        -> flux, pressure drop and energy at the OUTLET state of each stream (finite volumes with
        #                      one quadrature point; first order; L-stable).
        #   "segunda_ordem" -> flux at the MEAN state of the volume (implicit midpoint), pressures in the P^2 form with
        #                      the trapezoidal rule, energy at the mean state with the sealed end closed by its own
        #                      energy balance (`fechamento_ponta`); second order. Valid in the four branches.
        # Default "segunda_ordem" since 11-Nov-2026 (SS3dm). The article and the LMPD comparisons ask for "upwind".
        self.esquema_axial: str = "segunda_ordem"
        # Second order: equation for T_P[N] at the sealed end (03-Nov-2026, SS3dj). "balanco" = exact condition of the
        # continuous model, J [h_P(T_P, P_P, y_tip) - h_M(T_R, P_R, y_tip)] = U (T_R - T_P) at node N, with the
        # composition of the local tip flux in ZPerm[N]; with no positive flux at the tip (dead zone) it falls back to
        # extrapolation. "extrapolacao" = T_P[N] - 2 T_P[N-1] + T_P[N-2] = 0 and ZPerm[N] = ZPerm[N-1] (26-Oct), bit
        # for bit the previous code. No effect in upwind.
        self.fechamento_ponta: str = "balanco"
        # Second order: permeate composition of the last volume (17-Dec-2026, task 84, SS3fa). "ytip_ultimo" = mean of
        # the compositions of node N-1 and of the tip, (y[N-1] + y_tip)/2, with y_tip = J/sum J of the local flux,
        # computed in every evaluation from the current retentate at node N (segunda_ordem.ytip_do_retentado);
        # "media_vazoes" = mean of the flows of the two nodes, bit for bit the former code. Author's decision of 17-Dec: the default is
        # "ytip_ultimo", and the option stays in the private repository to study the shape of the error (task 85).
        # "meio_volume" (21-Dec-2026, task 102, SS3fj; default since then, author's decision for the master's thesis) =
        # in every volume the mean of the compositions of its two nodes, with y[N] = y_tip.
        self.composicao_ponta: str = "meio_volume"
        # Second order: mean pressure of the volume in the driving force. "integral" = exact mean of P with P^2 linear
        # in the volume (follows the pressure layer at the outlet of choked bores); "aritmetica" = (P_k-1 + P_k)/2.
        self.media_P_axial: str = "integral"
        # Second order: volumes with h*lambda above this value fall back to implicit Euler (L-stable). None = off.
        # Off by default: in 48 extreme candidates the midpoint did not oscillate (verification of 26-Oct, 3.3), and
        # switching makes the outer-loop map non-smooth where a volume changes side. The march does not accept it.
        self.corte_rigidez_axial = None

        # Fugacity-coefficient (phi) refresh cadence in the outer loop. phi is a
        # weak coupling, so it is recomputed from CoolProp only every K calls; in
        # between, the cached phi is applied to the current composition. 1 =
        # recompute every call (exact previous behaviour). 2 is ~2x faster but
        # NOT bit-identical to 1: on the second-order golden master (21
        # candidates) 498 of 947 fields change, the stage cut by up to 7.3e-6
        # relative (median 4.1e-8), tools/fase5_03dez/mede_phi_K.txt (03-Dec-2026).
        # K >= 3 can destabilize the pressure/fugacity coupling on some candidates.
        self.phi_refresh_every: int = 2

    # Backward-compatible alias: the flag was renamed use_fugacity ->
    # use_fugacity_and_Z (it now also switches the real-gas compressibility Z in
    # the pressure drop). Old code that sets/reads `use_fugacity` keeps working.
    @property
    def use_fugacity(self):
        """Alias of use_fugacity_and_Z (old name)."""
        return self.use_fugacity_and_Z

    @use_fugacity.setter
    def use_fugacity(self, value):
        """Alias of use_fugacity_and_Z (old name)."""
        self.use_fugacity_and_Z = value

    # ---------------------------------------
    # Setters
    # ---------------------------------------
    def set_feed(self, stream: Stream) -> None:
        """Assigns the feed stream to the simulator."""
        if not isinstance(stream, Stream):
            raise TypeError("feed must be a Stream")
        self.feed = copy.deepcopy(stream)
        # Note: Removed redundant 'self.feed.flow = self.feed.flow' (No-Op)

    def set_membrane_permeance(self, permeance_object: MembranePermeance) -> None:
        """Assigns the membrane permeance object."""
        if not isinstance(permeance_object, MembranePermeance):
            raise TypeError("permeance_object must be a MembranePermeance")
        self.permeance = permeance_object.permeance
        # Names of the permeance entries; run() puts them in the feed order.
        self._permeance_components = list(permeance_object.components)
        # State-dependent membrane (17-Dec-2026, task 80, SIMULATOR_CHANGELOG SS3fd): Arrhenius, Saberi or Saberi with
        # an Arrhenius correction (`MembranePermeance.model`). The simulator then evaluates Q per volume, at the mean
        # state of the volume, in the second-order scheme only. A fixed vector keeps the former path, bit for bit.
        _var = getattr(permeance_object, "model", None) in ("saberi", "arrhenius")
        self._permeance_model = permeance_object if _var else None

    def _align_permeance(self, components) -> None:
        """
        Reorder self.permeance to the feed components, by NAME. The two
            objects carry their own component lists, and pairing the arrays by
            position gave a silently wrong module when the orders differed.
            Idempotent: after the call both lists are in the feed order.
        """
        names = getattr(self, "_permeance_components", None)
        if names is None:
            return
        feed_names = list(components)
        if sorted(names) != sorted(feed_names) or len(set(names)) != len(names):
            raise ValueError(f"permeance components {names} do not match the feed components {feed_names}")
        if getattr(self, "_permeance_model", None) is not None:
            # State-dependent permeance (SS3fd): only in second order, where the flux of each volume is evaluated at
            # the mean state and Q enters per volume. The upwind path (Courant mesh, nodal Jacobians) takes a fixed
            # vector, so the combination is refused here, before the ladder, as a configuration error.
            if getattr(self, "esquema_axial", "segunda_ordem") != "segunda_ordem":
                raise ValueError(
                    "state-dependent permeance (MembranePermeance model 'arrhenius' or 'saberi') is implemented only in "
                    "the second-order axial scheme: set esquema_axial = 'segunda_ordem' or use a fixed permeance vector "
                    f"(esquema_axial = {getattr(self, 'esquema_axial', None)!r})")
            # model order <-> feed order, by NAME; the model keeps its own order
            self._q_para_modelo = [feed_names.index(c) for c in names]
            self._q_para_carga = [names.index(c) for c in feed_names]
            return
        if names != feed_names:
            P = np.asarray(self.permeance, float)
            self.permeance = P[[names.index(c) for c in feed_names]]
            self._permeance_components = feed_names

    def set_warm_start(self, profiles) -> None:
        """Provide converged profiles from a previous (similar) candidate to be
        used as the initial guess, accelerating convergence. `profiles` is the
        dict returned by `results.warm_start` (or assembled manually) with keys
        FRet, FPerm (each (NCells+1, n_comp)), PRet, PPerm (each (NCells+1,)),
        and T ((2*(NCells+1),)). Shape mismatches are ignored at run time and
        the simulator falls back to the cold linear guess."""
        self._warm_start = profiles

    def clear_warm_start(self) -> None:
        """Discard any previously set warm-start profiles."""
        self._warm_start = None


    def _rebuild_geometry(self, NCells, cell_sizes):
        """Rebuild self.geometry with a new cell count and/or non-uniform
        spacing, preserving every other geometric parameter."""
        g = self.geometry
        return SimulatorGeometryHFM(
            LSingleMembrane=g.LSingleMembrane, DiamShell=g.DiamShell,
            DiamFiber_o=g.DiamFiber_o, DiamFiber_i=g.DiamFiber_i,
            NFibers=g.NFibers, Void_Frac=g.Void_Frac, NCells=NCells,
            NumberOfMembranesInSerie=g.NumberOfMembranesInSerie,
            NumberOfTubesInParallel=g.NumberOfTubesInParallel,
            cell_sizes=cell_sizes)


    # ---------------------------------------
    # Helper methods -- all moved to other files
    # ---------------------------------------
    # Moved in the mechanical split of 10-Sep-2026; the aliases at the top of the class keep the old names.
    #   step 1  `_interpolate_warm_start` -> warm_start.py; `_dew_stability` -> dew_point.py;
    #           `_classify_outer` -> convergence.py (pure function; `_anderson_extrapolate` removed 28-Nov-2026, SS3ei)
    #   step 2  `_update_pressures` -> pressure_drop.py; `_fugacities`, `_get_fugacities` -> fugacity.py;
    #           `_energy_bulk_props`, `_thermo_reuse` -> thermo_cache.py (first parameter is the simulator)
    #   step 3  `_get_stream_compositions` -> compositions.py; `_log_errored_candidate`, `_write_errored_log`
    #           -> error_log.py

    # ---------------------------------------
    # Main Simulation Runner
    # ---------------------------------------
    def run(self) -> SimulatorResultsHFM:
        """
        Public entry point. Runs the simulation and returns a results object.

        On a physically infeasible pressure drop (frictional drop exceeding the
        available driving pressure), run() does NOT raise: it returns a results
        object flagged as infeasible so the enumeration checks the flag and
        moves on:

            results = sim.run()
            if not results.feasible:
                ...  # skip / trim candidate (results.infeasible_reason)

        When infeasible, all physical fields remain None.
        """
        # A configuration error (permeances that do not name the feed components) is raised here, before the
        # ladder, so it is not logged as an UNRESOLVED candidate. SS3cs
        if self.feed is not None:
            self._align_permeance(self.feed.components)
        # -----------------------------------------------------------------
        # Solver ladder: cumulative sum -> Marching -> Least-squares. Each stage is tried
        # and, on non-convergence, control passes to the next (cheap -> robust).
        #   cumulative_sum: frozen-fugacity linear solve of the mass balance by a cumulative sum (SS3dp; it was an LU
        #                   factorization until 12-Nov-2026 and the rung was called "LU" until 03-Dec-2026); fast,
        #                   handles normal (low module-Courant) candidates.
        #   Marching      : implicit forward march; makes the outer fugacity loop
        #                   contract on high module-Courant (oversized /
        #                   high-permeance) candidates where LU does not.
        #   Least-squares : trust-region solve with permeance homotopy; the final,
        #                   most robust resort. Partial-pressure model only since
        #                   28-Nov-2026: with fugacity the frozen-flux residual is
        #                   linear and this rung solved the same system as the first
        #                   one (review of 24-Nov-2026, item 6, SS3ef).
        # A rung whose solver fails raises RungNotConverged (falhas.py), which the
        # ladder treats like any non-convergence (item 7, SS3ef).
        # -----------------------------------------------------------------
        def _marca(res, degrau):
            """Record on the result which rung returned it (25-Nov-2026, SS3dy); Constraints_and_OF_HFM writes it to the
            run log. The last attempt below adds whether it came from a cold start and with phi at every pass."""
            res.degrau = degrau
            return res

        solver_ladder = (
            ("cumulative_sum", dict(prefer_marching=False, force_least_squares=False)),
            ("marching",       dict(prefer_marching=True,  force_least_squares=False)),
            ("least_squares",  dict(prefer_marching=False, force_least_squares=True)),
        )
        if self.use_fugacity:
            # Review of 24-Nov, item 6 (28-Nov-2026, SS3ef): with fugacity the least-squares rung solves the same linear
            # system as rung 1 (docs/Plano_Acoes_Revisao_26nov.docx, section 6), and none of the 79,838 candidates of
            # the run of 26-27 Nov reached it. The fugacity model has two rungs; the partial-pressure model keeps three.
            solver_ladder = solver_ladder[:2]
        def _run_ladder():
            """Try the rungs in order (cumulative sum, march, and least squares without fugacity) and return the first
            result. A rung that does not converge (SimulationNotConverged, RungNotConverged included) passes to the
            next rung. PressureDropInfeasible is a verdict read from a CONVERGED profile, so it ends the ladder with an
            infeasible result. Re-raises the last non-convergence when every rung fails."""
            last_exc = None
            for _name, _flags in solver_ladder:
                self._prefer_marching = _flags["prefer_marching"]
                self._force_least_squares = _flags["force_least_squares"]
                try:
                    return _marca(self._run_impl(), _name)
                except PressureDropInfeasible as e:
                    results = SimulatorResultsHFM()
                    results.feasible = False
                    results.infeasible_reason = str(e)
                    return _marca(results, _name)
                except SimulationNotConverged as e:
                    last_exc = e
            raise last_exc

        _phi0 = int(getattr(self, "phi_refresh_every", 1))
        _ws0 = getattr(self, "_warm_start", None)
        # Per-candidate wall-clock budget. Checked cooperatively inside the hot
        # loops (see Simulation_Deadline). A candidate that runs out is returned
        # as UNRESOLVED (`timed_out = True`), never silently as infeasible: it
        # was not proven infeasible, it was simply not finished.
        _deadline.arm(getattr(self, "time_budget_s", None))
        try:
            # The timeout guard must be the OUTERMOST handler. It previously sat
            # as a sibling of the phi-fallback clause below, so a timeout raised
            # during the fallback RETRY was not caught and escaped from run(),
            # killing the whole scenario in the batch runner. The budget is a
            # property of the candidate, not of the attempt, so every attempt
            # must be covered.
            try:
                try:
                    return _run_ladder()
                except SimulationTimeout:
                    raise
                except SimulationNotConverged:
                    # LAST ATTEMPT (tasks 15 and 16 of docs/estado/tarefas.md, 03-Dec-2026). Every rung failed, so the
                    # whole ladder is redone once from a cold start and with phi recomputed at every pass. A verdict
                    # comes only from a converged solution: feasible, a violated constraint, or PressureDropInfeasible
                    # read from the converged profile. A pressure clamp active on a non-converged iterate is not a
                    # verdict (it used to give "escada esgotada", infeasible by pressure). If this attempt also fails,
                    # its exception reaches the containment below and the candidate is UNRESOLVED (errored). Nothing
                    # would change on a second pass without a warm start and with phi already at every pass, so then
                    # the attempt is skipped.
                    if _ws0 is None and _phi0 <= 1:
                        raise
                    self._warm_start = None
                    self.phi_refresh_every = 1
                    res = _run_ladder()
                    res.retentativa_fria = _ws0 is not None
                    res.phi_cada_passada = _phi0 > 1
                    return res
                except Exception:
                    # The phi-refresh cadence (phi_refresh_every > 1) can destabilize
                    # the pressure/fugacity coupling on some high-stage-cut candidates
                    # (phi stops being "weak" when the composition changes sharply).
                    # Recover EXACTLY by retrying with phi recomputed every iteration.
                    if _phi0 > 1:
                        self.phi_refresh_every = 1
                        res = _run_ladder()
                        res.phi_cada_passada = True
                        return res
                    raise
            except SimulationTimeout:
                results = SimulatorResultsHFM()
                results.feasible = False
                results.timed_out = True
                results.infeasible_reason = (
                    f"NOT RESOLVED: exceeded the {self.time_budget_s:g} s "
                    f"simulation time budget. This candidate was skipped for "
                    f"cost and is NOT proven infeasible -- re-run it with a "
                    f"larger budget before relying on the enumeration.")
                return results
            except Exception as e:
                # CONTAINMENT. Anything that is neither non-convergence, nor
                # proven infeasibility, nor the time budget is an unexpected
                # failure of THIS candidate -- typically a property call that
                # cannot be evaluated at the state reached. Such an exception
                # used to propagate out of run() and abort the ENTIRE
                # enumeration in Main_Design, discarding hours of work over one
                # bad candidate. (Observed: a NaN membrane composition from a
                # permeate dead zone reached CoolProp and killed a full S4 run
                # at candidate 8428 of 154473.)
                #
                # The candidate is skipped, exactly like a timed-out one, and
                # for the same reason it is NOT proven infeasible: we failed to
                # evaluate it, which says nothing about its feasibility.
                results = SimulatorResultsHFM()
                results.feasible = False
                results.errored = True
                results.infeasible_reason = (
                    f"NOT RESOLVED: {type(e).__name__}: {e}. This candidate was "
                    f"skipped after an unexpected failure and is NOT proven "
                    f"infeasible -- see errored_candidates.log and re-run it "
                    f"before relying on the enumeration.")
                self._log_errored_candidate(e)
                return results
        finally:
            _deadline.clear()   # must never leak into the next candidate
            self.phi_refresh_every = _phi0
            self._warm_start = _ws0
            self._prefer_marching = False
            self._force_least_squares = False

    def _fugacidades_efetivas(self, fug_ret, fug_perm, FRetCell, FPermCell, PRetCell, PPermCell):
        """Second order. Arrays shaped like the nodal fugacities, (NCells+1, nc), holding the fugacity of the MEAN
        state of each volume k at the positions the mass balance reads for volume k: retentate at [k], permeate at
        [k-1]. So J_k = Q A_k (f_R,mean - f_P,mean) comes out of the same code (residuals, linear solve, least
        squares). Formula in `segunda_ordem.forca_motriz`; nodal phi from the `fugacities` cache. Units of the input
        fugacities (Pa). Also sets self._n_rigidos (volumes switched to implicit Euler)."""
        from .segunda_ordem import forca_motriz
        dR, dP, _rig = forca_motriz(FRetCell, FPermCell, PRetCell, PPermCell, self._q_atual(), self.geometry.AREA_SEG,
                                    phiR=self._phi_ret, phiP=self._phi_perm,
                                    modo_P=self.media_P_axial, corte_rigidez=self.corte_rigidez_axial,
                                    ytip_ultimo=getattr(self, "_ytip", False),
                                    meio_volume=getattr(self, "_meio", False))
        ef_ret = np.array(fug_ret, dtype=float, copy=True)
        ef_perm = np.array(fug_perm, dtype=float, copy=True)
        ef_ret[1:] = dR
        ef_perm[:-1] = dP
        self._n_rigidos = 0 if _rig is None else int(_rig.sum())
        return ef_ret, ef_perm

    def _configura_segunda_ordem(self, module, com_phi):
        """Hand the second-order scheme to the mass module (both module types accept the same attributes)."""
        module.segunda_ordem = True
        module.media_P = self.media_P_axial
        module.corte_rigidez = self.corte_rigidez_axial
        module.ytip_ultimo = getattr(self, "_ytip", False)
        module.meio_volume = getattr(self, "_meio", False)
        if com_phi:
            module.phi_nos = (np.asarray(self._phi_ret, dtype=float), np.asarray(self._phi_perm, dtype=float))

    # ---------------------------------------------------------
    # State-dependent permeance (17-Dec-2026, task 80, SIMULATOR_CHANGELOG SS3fd)
    # ---------------------------------------------------------
    def _q_variavel(self) -> bool:
        """True when the membrane permeance depends on the state (MembranePermeance model 'arrhenius' or 'saberi')."""
        return getattr(self, "_permeance_model", None) is not None

    def _q_atual(self):
        """Permeance in use: the fixed vector (nc,) or, with a state-dependent membrane, the current profile (N+1, nc) of
        this attempt (volumes, then the sealed end; see `segunda_ordem.q_volume`)."""
        return self._Q_vol if self._q_variavel() else self.permeance

    def _phi_retentado_q(self, components, ZR, PR, TR):
        """Retentate fugacity coefficients at the nodes (N+1, nc) from a HEOS flash of their own, for the Saberi permeance
        when the pass has no phi (partial pressures, or before the first fugacity pass). Author's decision of
        17-Dec-2026 (D8.2): the fugacity of Q is HEOS (Rafael fitted with Peng-Robinson; that is a later task). phi
        outside [1e-6, 1e3] or not finite is replaced by 1, as `fugacity._sanear_phi` does without a previous phi."""
        PR = np.asarray(PR, dtype=float)
        obj = getattr(self, "_prop_q_cache", None)
        if obj is None or obj.NStates != len(PR) or list(obj.components) != list(components):
            obj = MixPropertiesCoolPropHEOS(components=components, P=PR, T=TR, Z=ZR, force_gas_phase=True,
                                            eos=self.eospackage)
            self._prop_q_cache = obj
        else:
            obj.set_conditions(P=PR, T=TR, Z=ZR)
        obj.update_all()
        f = np.array([st["components"]["fugacity"] for st in obj.props], dtype=float)
        phi = f / np.maximum(np.asarray(ZR, dtype=float) * PR[:, None], 1e-300)
        mau = (~np.isfinite(phi)) | (phi < 1e-6) | (phi > 1e3)
        return np.where(mau, 1.0, phi)

    def _permeancia_volumes(self, components, FRet, FPerm, PRet, T):
        """State-dependent permeance profile, (N+1, nc) in the feed order [mol/(m2 s Pa)]: rows 0..N-1 the volumes, row N
        the sealed end (state of node N: T_R[N], f_N,i = phiR_N,i xR_N,i PR_N), where the local tip flux is evaluated.

        This is the single place where the state of Q is chosen (author's decisions D6 and D7, 17-Dec-2026): the MEAN
        state of each volume, on the RETENTATE side,
            T_k = (T_R[k-1] + T_R[k]) / 2,     f_k,i = phiR_k,i * xR_k,i * PR_k,
        with xR_k the composition of the mean flows (`composicoes_medias`), PR_k the mean pressure of the driving force
        (`media_pressao`, mode `media_P_axial`) and phiR_k the mean of the nodal phi, the same means as the driving
        force (`coeficientes_medios`). phi of the pass when use_fugacity is on, otherwise a retentate HEOS flash of its
        own (`_phi_retentado_q`); Arrhenius alone needs no fugacity. Saberi uses the retentate fugacity as in Rafael
        Cypriano (2023), Eqs. 3.41-3.42. Raises ValueError when the model returns a non-finite or negative permeance."""
        from .segunda_ordem import composicoes_medias, media_pressao
        modelo = self._permeance_model
        FRet = np.asarray(FRet, dtype=float)
        PRet = np.asarray(PRet, dtype=float)
        N = FRet.shape[0] - 1
        TR = np.asarray(T, dtype=float)[:N + 1]
        # volumes at the mean state, then the sealed end at node N (author's decision of 17-Dec-2026)
        T_vol = np.append(0.5 * (TR[:-1] + TR[1:]), TR[-1])
        f_vol = None
        if modelo.model == "saberi":
            # nodal retentate composition as the tip closure reads it (`_ponta_fechada`: ZRet[N])
            _, _, ZR, _ = self._get_stream_compositions(FRet, np.asarray(FPerm, dtype=float))
            phiR = getattr(self, "_phi_ret", None) if self.use_fugacity else None
            if phiR is None or np.shape(phiR) != FRet.shape:
                phiR = self._phi_retentado_q(components, ZR, PRet, TR)
            phiR = np.asarray(phiR, dtype=float)
            xRm = composicoes_medias(FRet, np.zeros_like(FRet))[0]
            PRm = media_pressao(PRet[:-1], PRet[1:], self.media_P_axial)
            f_vol = np.vstack([0.5 * (phiR[:-1] + phiR[1:]) * PRm[:, None] * xRm,
                               (phiR[-1] * np.asarray(ZR, dtype=float)[-1] * PRet[-1])[None, :]])
            f_vol = np.maximum(f_vol, 0.0)[:, self._q_para_modelo]
        Q = np.asarray(modelo.calculate_permeance(temperature=T_vol, fugacity=f_vol), dtype=float)
        if Q.shape != (N + 1, len(components)):
            raise ValueError(f"state-dependent permeance returned shape {Q.shape}, expected {(N + 1, len(components))}")
        Q = Q[:, self._q_para_carga]
        if not (np.all(np.isfinite(Q)) and np.all(Q >= 0.0)):
            raise ValueError("state-dependent permeance is not finite and non-negative at the current state")
        return Q

    def _atualiza_q(self, v, FRet, FPerm, PRet, T):
        """New permeance profile from the state given; stores it in v.Permeance and self._Q_vol and returns the change
        max_k,i |Q_new - Q_old| / max(|Q_old|, 1e-30), the criterion of the oficial implementation (Sabrina, 830abdf)."""
        Q_novo = self._permeancia_volumes(v.components, FRet, FPerm, PRet, T)
        Q_ant = np.asarray(v.Permeance, dtype=float)
        err = float(np.max(np.abs(Q_novo - Q_ant) / np.maximum(np.abs(Q_ant), 1e-30)))
        v.Permeance = Q_novo
        self._Q_vol = Q_novo
        return err

    def _erro_q(self, v, FRet, FPerm, PRet, T):
        """Same change as `_atualiza_q`, without storing: consistency of Q with a state."""
        Q_novo = self._permeancia_volumes(v.components, FRet, FPerm, PRet, T)
        Q_ant = np.asarray(v.Permeance, dtype=float)
        return float(np.max(np.abs(Q_novo - Q_ant) / np.maximum(np.abs(Q_ant), 1e-30)))

    def _ramo_permeancia(self, v):
        """Branch 4 with a state-dependent permeance (partial pressures, no pressure drop; SS3fd). With a fixed Q this
        configuration has no outer loop: the initial balance is the simulation. Here Q depends on the state, so a fixed
        point: Q from the current state, mass balance solved with Q frozen (same module and solver ladder as the initial
        balance), until the flows and Q settle, max|dF| < iteration_tolerance and max|dQ/Q| < iteration_tolerance.
        Raises SimulationNotConverged after max_num_iterations passes.

        Reads from v: FPermCell_fin, FRetCell_fin, PPermCell_fin, PRetCell_fin, Permeance, T_guess, _hist, components,
        module. Writes to v: FPermCell_fin, FPermCell_guess, FRetCell_fin, FRetCell_guess, Permeance, info, solver."""
        module = v.module
        FR = np.asarray(v.FRetCell_fin, dtype=float)
        FP = np.asarray(v.FPermCell_fin, dtype=float)
        _hist = v._hist
        err_f = err_q = np.inf
        solver = info = None
        for _it in range(self.max_num_iterations):
            _deadline.check()   # per-candidate wall-clock budget
            err_q = self._atualiza_q(v, FR, FP, v.PRetCell_fin, v.T_guess)
            module.Permeance = v.Permeance
            x0 = module.initial_guess(FR, FP)
            solver = MassBalanceSolverHFM(module)
            sol, FRn, FPn, info = solver.solve(x0, tol=self.solver_tolerance, verbose=self.verbose_least_squares)
            self._solver_paths.add(info.get('path', '?'))
            if info.get('march_exit'):
                self._march_exit = info['march_exit']
            err_f = max(np.max(np.abs(FR - FRn)), np.max(np.abs(FP[:-1, :] - FPn[:-1, :])))
            FR, FP = FRn, FPn
            _hist.append(float(max(err_f, err_q)))
            if err_f < self.iteration_tolerance and err_q < self.iteration_tolerance:
                self._outer_diag = {"branch": 4, "exit": "converged", "iters": len(_hist), "permeance_error": err_q}
                break
        else:
            _lab, _st = self._classify_outer(_hist)
            self._outer_diag = {"branch": 4, "exit": _lab, **_st}
            raise SimulationNotConverged(
                f"Branch 4 (variable permeance) não convergiu [{_lab}]: erro fluxo={err_f:.3e}, erro Q={err_q:.3e} "
                f">= tol={self.iteration_tolerance:.3e} após {self.max_num_iterations} iterações.")
        v.FRetCell_fin = v.FRetCell_guess = FR
        v.FPermCell_fin = v.FPermCell_guess = FP
        v.info = info
        v.solver = solver

    def _ponta_fechada(self, components, ZRet, PRet, PPerm, T_guess, NCells, Permeance):
        """Local permeate composition and flux at the sealed end (node N), for the tip energy balance (second order,
        FECHAMENTO_PONTA = 'balanco'; 03-Nov-2026, SS3dj).

        fR = phi_R[N] x_R[N] P_R[N] [Pa], with the retentate phi of the last fixed point, the same as the mass balance.
        phi_P at the tip composition, from a CoolProp state of its own at T_P[N] of the guess and P_P[N] (inside the
        composition fixed point). Without fugacity (partial pressures), phi = 1, as in the mass balance. Returns the
        dict of `segunda_ordem.composicao_ponta` (y, J, S, it), or None when there is no positive flux at the tip."""
        from .segunda_ordem import composicao_ponta, q_ponta
        N = int(NCells)
        Q = np.asarray(q_ponta(Permeance), dtype=float)
        xR = np.asarray(ZRet[N], dtype=float)
        PR, PP = float(PRet[N]), float(PPerm[N])
        com_phi = bool(self.use_fugacity) and getattr(self, "_phi_ret", None) is not None
        phiR = np.asarray(self._phi_ret[N], dtype=float) if com_phi else np.ones(len(Q))
        fR = phiR * xR * PR
        if not com_phi:
            return composicao_ponta(Q, fR, PP)
        TP = float(T_guess[-1])
        phiP0 = np.asarray(self._phi_perm[N], dtype=float) if getattr(self, "_phi_perm", None) is not None else None

        def phi_de_y(y):
            """Permeate fugacity coefficients at the tip composition y, (nc,), at P_P[N] and T_P[N]."""
            obj = getattr(self, "_prop_ponta_cache", None)
            if obj is None or list(obj.components) != list(components):
                obj = MixPropertiesCoolPropHEOS(components=components, P=[PP], T=[TP], Z=[y],
                                                force_gas_phase=True, eos=self.eospackage)
                self._prop_ponta_cache = obj
            else:
                obj.set_conditions(P=[PP], T=[TP], Z=[y])
            obj.update_all()
            phi = np.asarray(obj.props[0]["components"]["fugacity_coefficient"], dtype=float)
            # same range as fugacity._sanear_phi; outside it, the starting phi (or 1)
            mau = (~np.isfinite(phi)) | (phi < 1e-6) | (phi > 1e3)
            if mau.any():
                phi = np.where(mau, phiP0 if phiP0 is not None else 1.0, phi)
            return phi

        return composicao_ponta(Q, fR, PP, phiP=phiP0, phiP_de_y=phi_de_y)

    def _run_impl(self) -> SimulatorResultsHFM:
        """
        Executes the HFM simulation, coupling mass and energy balances.
        Returns: SimulatorResultsHFM object containing all simulation outputs.
        """
        # 28-Nov-2026 (review of 24-Nov, item 11): the 995-line body became the methods below, one per section, with
        # the same text. The candidate variables, formerly locals, live in `v`; each method states in its docstring
        # what it reads and writes. Golden master and every branch bit for bit (tools/revisao_codigo_24nov/).
        v = SimpleNamespace()
        self._prepara(v)
        self._chute_inicial(v)

        # ---------------------------------------------------------
        # 3. OUTER LOOP: Mass and Energy Balance Coupling
        # ---------------------------------------------------------
        # --- ADAPTATIVE INITIALIZATION (OUTSIDE FOR) ---
        alpha = 0.30  # first approximation
        alpha_min = 0.01  # min step
        alpha_max = 1.00  # allow full step when convergence is monotone
        error_prev = np.inf
        # Error trajectory of whichever outer branch runs. Fed to
        # _classify_outer so a non-converged candidate reports HOW it failed
        # (oscillating / stalled / descending) instead of just "não convergiu".
        _hist = []
        self._outer_diag = None

        # Damping of the temperature update (adaptive). Starts at a FULL step:
        # see ENERGY_ALPHA_INIT for the measurements behind that choice.
        alpha_energy = self.ENERGY_ALPHA_INIT
        error_prev_energy = np.inf
        _guarda(v, locals(), ('_hist', 'alpha', 'alpha_energy', 'alpha_max', 'alpha_min', 'error_prev', 'error_prev_energy',))

        for itermain in range(self.max_num_iterations):
            _deadline.check()   # per-candidate wall-clock budget
            
            # -----------------------------------------------------
            # BRANCHES 1 AND 3: fugacity, with or without pressure drop
            # -----------------------------------------------------
            # Branches 1 (fugacity) and 3 (fugacity + pressure drop) share one loop; branch 3 only adds the pressure
            # update at the start of each pass. Unified on 14-Nov-2026 (SS3dq), bit for bit.
            if self.use_fugacity:
                self._ramos_fugacidade(v)

            # -----------------------------------------------------
            # BRANCH 2: Pressure Drop ONLY
            # -----------------------------------------------------
            elif self.pressure_drop and not self.use_fugacity:
                self._ramo_queda_de_pressao(v)

            # BRANCH 4 with a state-dependent permeance (SS3fd): fixed point on Q; with a fixed Q nothing runs here
            elif self._q_variavel():
                self._ramo_permeancia(v)

            # end of the mass pass (common to all branches)
            self._passada_massa(v)

            # ---------------------------------------------------------
            # 5. ENERGY MODEL
            # ---------------------------------------------------------
            if self.energy:
                if self._passada_energia(v):
                    if not self._q_variavel():
                        break
                    # State-dependent Q (SS3fd): the temperature has settled, but Q must also agree with the new
                    # temperature; otherwise one more pass, whose branch re-evaluates Q there.
                    _err_qe = self._erro_q(v, v.FRetCell_fin, v.FPermCell_fin, v.PRetCell_fin, v.T_guess)
                    if isinstance(self._outer_diag, dict):
                        self._outer_diag["energy_permeance_error"] = _err_qe
                    if _err_qe < self.iteration_tolerance:
                        break
            else:
                break
        else:
            raise SimulationNotConverged(
                f"Acoplamento energia<->massa não convergiu: |dT|={v.error:.3e} K "
                f">= tol={self.ENERGY_CONVERGENCE_TOL:.3e} após {self.max_num_iterations} iterações."
            )

        # Consistency of the final Q with the final state. Since SS3ff (author, 17-Dec-2026) it is a measure of the final
        # gate ('permeancia' in portao.LIMITES): above its limit the candidate did not converge (next rung, last attempt,
        # UNRESOLVED), never infeasible. Until then it was only reported (SS3fd).
        self._erro_q_final = None
        if self._q_variavel():
            self._erro_q_final = self._erro_q(v, v.FRetCell_fin, v.FPermCell_fin, v.PRetCell_fin, v.T_guess)
            if isinstance(self._outer_diag, dict):
                self._outer_diag["final_permeance_error"] = self._erro_q_final
        self._portao_final(v)
        self._orvalho(v)
        return self._hidraulica_e_chute_quente(v)

    def _prepara(self, v):
        """Sections 1 and 1b of the former _run_impl: properties, feed, axial scheme and mesh. Raises RuntimeError without a
        feed and ValueError for an unknown scheme or tip closure.

        Reads from v: nothing.
        Writes to v: FFeed, NCells, PFeed, PPerm, Permeance, R, TFeed, _ponta, _ponta_balanco, _seg, components, feed,
        n_comp, props."""
        # ---------------------------------------------------------
        # 1. Setup Properties & Initial Conditions
        # ---------------------------------------------------------
        self.properties = MixtureProperties(
            components=self.feed.components,
            MU=self.feed.viscosity,
            M=self.feed.molecularweight,
            method=self.VISCOSITY_METHOD
        )

        # Reset the phi-refresh and Z caches for this run (fresh per ladder stage).
        # Which ladder rungs actually produced solutions in this run. The fast
        # paths fail silently and fall through, so this is the only way to see
        # from a result that it came from the last-resort solver.
        self._solver_paths = set()
        self._fug_call_count = 0
        self._phi_ret = None
        self._Z_ret_last = None
        self._Z_perm_last = None
        # State of the previous attempt that must not leak into this one (30-Nov-2026, Fase 3 of the general review,
        # SS3el): `_phi_perm` was kept while `_phi_ret` was reset, and `_sanear_phi` falls back to it; `_march_exit`
        # reported the march of an earlier rung; and a `_pressure_violated` left True by an earlier rung could turn an
        # exhausted ladder into "infeasible by pressure" even when the last rung failed before any pressure update.
        self._phi_perm = None
        self._march_exit = None
        self._pressure_violated = False

        feed = self.feed

        if feed is None:
            raise RuntimeError("Feed stream not set")

        components = feed.components
        FFeed_total = feed.flow / self.geometry.NumberOfTubesInParallel

        ZFeed = feed.composition
        FFeed = FFeed_total * np.array(ZFeed)

        PFeed = feed.pressure
        TFeed = feed.temperature
        props = self.properties
        self._align_permeance(components)
        Permeance = self.permeance
        n_comp = len(components)
        PPerm = self.PPerm
        R = self.GAS_CONSTANT_R
        NCells = self.geometry.NCells

        # ---------------------------------------------------------
        # 1b. Mesh: cell COUNT (Courant sizing) + cell SPACING (mesh_type)
        # ---------------------------------------------------------
        # N_Partitions is treated as a MINIMUM; the Courant criterion may ask for
        # more cells on high-permeance candidates. The cell SPACING is then set by
        # self.mesh_type ("uniform" default; "fixed" = geometric mesh fine at the
        # inlet, ~3-4x fewer cells at equal accuracy for low-stage-cut candidates,
        # see mesh_study/).
        N_partitions_min = NCells
        _esq = getattr(self, "esquema_axial", "segunda_ordem")
        if _esq not in ("upwind", "segunda_ordem"):
            raise ValueError(f"esquema_axial desconhecido: {_esq!r} (use 'upwind' ou 'segunda_ordem')")
        _seg = _esq == "segunda_ordem"
        _fech = getattr(self, "fechamento_ponta", "balanco")
        if _seg and _fech not in ("balanco", "extrapolacao"):
            raise ValueError(f"fechamento_ponta desconhecido: {_fech!r} (use 'balanco' ou 'extrapolacao')")
        _ponta_balanco = _seg and _fech == "balanco"
        _comp_ponta = getattr(self, "composicao_ponta", "meio_volume")
        if _seg and _comp_ponta not in ("meio_volume", "ytip_ultimo", "media_vazoes"):
            raise ValueError(f"composicao_ponta desconhecida: {_comp_ponta!r} "
                             "(use 'meio_volume', 'ytip_ultimo' ou 'media_vazoes')")
        self._ytip = _seg and _comp_ponta in ("ytip_ultimo", "meio_volume")
        self._meio = _seg and _comp_ponta == "meio_volume"
        _ponta = None
        self._ponta_recuos = 0
        self._n_rigidos = 0
        # Second order (11-Nov-2026, SS3dm): the number of volumes is N_Partitions, without the local depletion
        # criterion. That criterion contained the first-order error of upwind; over the 116,531 candidates of the six
        # runs of 06-Nov it never asked for more than 20 volumes (tools/tolerancias_lote_11nov/conta_courant.txt).
        if _seg:
            N_exp = 0
        else:
            try:
                _courant_sizes = build_courant_adaptive_mesh(
                    L=self.geometry.LHidraulic,
                    AREA_PER_L=self.geometry.AREA_PER_L,
                    PFeed=PFeed,
                    FFeed_total_per_tube=FFeed_total,
                    Q=np.asarray(Permeance, dtype=float),
                    co_target=0.8,
                    N_abs_max=1000,
                    max_frac=0.1,
                )
                N_exp = len(_courant_sizes)
            except Exception:
                N_exp = 0

        NCells = N_exp if N_exp > N_partitions_min else N_partitions_min

        mesh_type = getattr(self, "mesh_type", "uniform")
        if mesh_type == "fixed":
            _cs = fixed_ratio_mesh(self.geometry.LHidraulic, NCells,
                                   getattr(self, "mesh_ratio", 40.0))
        else:  # "uniform"
            _cs = None
        if _cs is not None or NCells != self.geometry.NCells:
            self.geometry = self._rebuild_geometry(NCells, _cs)
        self._N_adapt = NCells
        if self._q_variavel():
            # State-dependent permeance (SS3fd): first profile at the feed state on the whole module (T_feed, the feed
            # composition and pressure); the outer loop then evaluates it at the mean state of each volume.
            self._Q_vol = None
            v.components = components
            v.Permeance = np.zeros((NCells + 1, n_comp))
            Permeance = self._permeancia_volumes(components, np.tile(FFeed, (NCells + 1, 1)),
                                                 np.zeros((NCells + 1, n_comp)), np.full(NCells + 1, float(PFeed)),
                                                 np.full(2 * (NCells + 1), float(TFeed)))
            self._Q_vol = Permeance
        _guarda(v, locals(), (
            'FFeed', 'NCells', 'PFeed', 'PPerm', 'Permeance', 'R', 'TFeed', '_ponta', '_ponta_balanco', '_seg', 'components',
            'feed', 'n_comp', 'props',
        ))

    def _chute_inicial(self, v):
        """Section 2 of the former _run_impl: warm or cold guess, initial mass balance, initial temperatures.

        Reads from v: FFeed, NCells, PFeed, PPerm, Permeance, R, TFeed, _seg, n_comp, props.
        Writes to v: FPermCell_fin, FPermCell_guess, FRetCell_fin, FRetCell_guess, FugacityPerm, FugacityRet,
        PPermCell_fin, PPermCell_guess, PRetCell_fin, PRetCell_guess, T_guess, info, module, solver, x0."""
        (FFeed, NCells, PFeed, PPerm, Permeance, R, TFeed, _seg, n_comp, props,) = _le(v, (
            'FFeed', 'NCells', 'PFeed', 'PPerm', 'Permeance', 'R', 'TFeed', '_seg', 'n_comp', 'props',
        ))

        # ---------------------------------------------------------
        # 2. Initial Fast Mass Balance (No Pressure Drop)
        # ---------------------------------------------------------
        ws = getattr(self, "_warm_start", None)
        ws_ok = False
        if ws is not None:
            try:
                ws = self._interpolate_warm_start(ws, NCells, n_comp)
                ws_ok = ws is not None
            except Exception:
                ws_ok = False

        if ws_ok:
            PRetCell_guess = ws["PRet"].copy()
            PPermCell_guess = ws["PPerm"].copy()
            # Pressure boundary conditions imposed on the inherited profile, as is done for the feed flows below.
            # `update_pressures` only writes nodes k >= 1, so without this P_R(0) keeps the value of the candidate
            # that produced the warm start; across scenarios in one process that leaked the feed pressure (S2 ran at
            # 60 bar after S1). 29-Sep-2026, SS3cb.
            PRetCell_guess[0] = PFeed
            PPermCell_guess[0] = PPerm
        else:
            PRetCell_guess = np.linspace(PFeed, PFeed, NCells + 1)
            PPermCell_guess = np.linspace(PPerm, PPerm + 0, NCells + 1)

        module = MassBalanceWithoutPressureDropHFM(
            geometry=self.geometry, properties=props, R=R, T=TFeed, Permeance=Permeance,
            n_comp=n_comp, FFeed=FFeed, PFeed=PFeed, PPerm=PPerm,
            PRetCell=PRetCell_guess, PPermCell=PPermCell_guess
        )
        module.prefer_marching = getattr(self, "_prefer_marching", False)
        module.force_least_squares = getattr(self, "_force_least_squares", False)
        if _seg:
            # partial pressures (mass-only and branch 2, and the initial guess of branches 1 and 3)
            self._configura_segunda_ordem(module, com_phi=False)

        # Mass-balance tolerances all derive from `iteration_tolerance` -- it is
        # the one convergence knob for the mass side (energy has its own,
        # ENERGY_CONVERGENCE_TOL). The inner fixed point inside
        # solve_partial_pressure_fast measures an ABSOLUTE error on component
        # flows [mol/s], so the tolerance is scaled by the total feed flow to
        # keep it dimensionally meaningful across candidates.
        _f_scale = max(float(np.sum(FFeed)), 1.0)
        self._f_scale = _f_scale
        # Standalone use (mass-only, no outer loop): the inner solve IS the
        # simulation, so it must meet `iteration_tolerance` itself. INNER_TOL_
        # FLOOR_FACTOR keeps it safely inside that criterion rather than exactly
        # on it.
        module.inner_tol = self.INNER_TOL_FLOOR_FACTOR * self.iteration_tolerance * _f_scale
        # Tolerance of the marching solver's outer loop (Newton since SS3eo). This one measures
        # |G - u| on the permeate COMPOSITION, which is dimensionless, so it is
        # derived from `iteration_tolerance` DIRECTLY and must NOT be scaled by
        # _f_scale the way `inner_tol` is -- `inner_tol` is an absolute flow in
        # mol/s and the two are not interchangeable.
        #
        # Before SS3bl `solve_marching_fast` ran on its hardcoded 1e-11, 100 000x tighter than the loop consuming its
        # result, and its phase 2 (then Anderson-accelerated) routinely exhausted all 400 iterations on a plateau.
        module.march_tol = self.MARCH_TOL_FRACTION * self.iteration_tolerance
        module.march_res_accept = self.iteration_tolerance   # acceptance of the march (SS3el)

        if ws_ok:
            FRetCell_guess = ws["FRet"].copy()
            FPermCell_guess = ws["FPerm"].copy()
            # Enforce the feed boundary condition exactly on the warm-started flow.
            FRetCell_guess[0, :] = FFeed
        else:
            FRetCell_guess = np.zeros((NCells + 1, n_comp))
            FPermCell_guess = np.zeros((NCells + 1, n_comp))
            for i in range(n_comp):
                FRetCell_guess[:, i] = np.linspace(FFeed[i], FFeed[i] * 0.9, NCells + 1)
                FPermCell_guess[:, i] = np.linspace(FFeed[i] * 0.5, 1e-12, NCells + 1)

        solver = MassBalanceSolverHFM(module)

        # Whether the initial mass-only balance must run here:
        #  - cold start (no warm start): always, it produces the starting guess.
        #  - MASS-ONLY config (no fugacity, no pressure drop): ALWAYS, because
        #    there is no outer branch below to re-solve the candidate -- this
        #    solve IS the simulation and it is what populates module.last_FMemb.
        #  - warm-started fugacity/pressure config: skip it. The branch below
        #    re-solves the current candidate from the (better) warm-start profile;
        #    running the mass-only solve would only waste a solve and overwrite
        #    that good guess with an over-permeated mass-only one.
        mass_only = (not self.use_fugacity) and (not self.pressure_drop)
        if (not ws_ok) or mass_only:
            x0 = module.initial_guess(FRetCell_guess, FPermCell_guess)
            sol, FRetCell_guess, FPermCell_guess, info = solver.solve(
                x0, tol=self.solver_tolerance, verbose=self.verbose_least_squares)
            self._solver_paths.add(info.get('path', '?'))
            if info.get('march_exit'):
                self._march_exit = info['march_exit']

        if ws_ok and ws.get("T") is not None:
            T_guess = ws["T"].copy()
            # Same for the retentate inlet temperature (node 0 of the retentate block). SS3cb.
            T_guess[0] = TFeed
        else:
            T_guess = np.zeros(2 * (NCells + 1))
            T_guess[:NCells + 1] = np.linspace(TFeed, TFeed - 1, NCells + 1)
            T_guess[NCells + 1:] = np.full(NCells + 1, TFeed - 1.0)

        # Without the energy balance the model is ISOTHERMAL at the feed temperature on both sides. Until 04-Oct-2026
        # it ran on the initial guess above (retentate from T_feed to T_feed - 1 K, permeate at T_feed - 1 K), which
        # only exists to give the energy balance a starting point. Code review B19.
        if not self.energy:
            T_guess = np.full(2 * (NCells + 1), float(TFeed))

        FugacityRet = np.zeros((NCells+1, n_comp))
        FugacityPerm = np.zeros((NCells+1, n_comp))

        if not self.use_fugacity and not self.pressure_drop:
            FRetCell_fin = FRetCell_guess
            FPermCell_fin = FPermCell_guess
            PRetCell_fin = PRetCell_guess
            PPermCell_fin = PPermCell_guess
        _guarda(v, locals(), (
            'FPermCell_fin', 'FPermCell_guess', 'FRetCell_fin', 'FRetCell_guess', 'FugacityPerm', 'FugacityRet',
            'PPermCell_fin', 'PPermCell_guess', 'PRetCell_fin', 'PRetCell_guess', 'T_guess', 'info', 'module', 'solver', 'x0',
        ))

    def _ramos_fugacidade(self, v):
        """Branches 1 and 3 of the outer loop (fugacity, with or without pressure drop): fixed point on the fugacities with
        the mass balance solved at frozen fugacity. Raises SimulationNotConverged after max_num_iterations passes.

        Reads from v: FFeed, FPermCell_guess, FRetCell_guess, NCells, PFeed, PPerm, PPermCell_guess, PRetCell_guess, Permeance,
        R, T_guess, _fug_nos, _hist, _seg, alpha, alpha_max, alpha_min, components, error_fugacity, error_prev, n_comp,
        props.
        Writes to v: FPerm, FPermCell_fin, FPermCell_guess, FRet, FRetCell_fin, FRetCell_guess, FugacityPerm, FugacityRet,
        PPermCell_fin, PPermCell_guess, PRetCell_fin, PRetCell_guess, ZPerm, ZRet, _fug_nos, _lab, _st, alpha,
        error_fugacity, error_prev, info, module, solver, x0."""
        (FFeed, FPermCell_guess, FRetCell_guess, NCells, PFeed, PPerm, PPermCell_guess, PRetCell_guess, Permeance, R,
         T_guess, _fug_nos, _hist, _seg, alpha, alpha_max, alpha_min, components, error_fugacity, error_prev, n_comp,
         props,) = _le(v, (
            'FFeed', 'FPermCell_guess', 'FRetCell_guess', 'NCells', 'PFeed', 'PPerm', 'PPermCell_guess', 'PRetCell_guess',
            'Permeance', 'R', 'T_guess', '_fug_nos', '_hist', '_seg', 'alpha', 'alpha_max', 'alpha_min', 'components',
            'error_fugacity', 'error_prev', 'n_comp', 'props',
        ))
        _ramo = 3 if self.pressure_drop else 1
        _nome_ramo = 'fugacity + pressure drop' if self.pressure_drop else 'fugacity'
        for iter_fugacity in range(self.max_num_iterations):
            _deadline.check()   # per-candidate wall-clock budget
            FRet, FPerm, ZRet, ZPerm = self._get_stream_compositions(FRetCell_guess, FPermCell_guess)
            if self.pressure_drop:
                # Relax the pressure with the SAME alpha as the flows.
                #
                # A full Picard step on the pressure with a damped step on the flows drove a period-2 limit cycle
                # on narrow-bore candidates (outer error 0.77, 0.18, 0.71, 0.18, ...), which were then taken as
                # infeasible. With the same alpha they converge (S5/8428, S5/18063, S3/29007: 18 s without
                # convergence -> 0.10-0.11 s) to the same fixed point. Iteration 0 takes the full step: the incoming
                # guess is only the feed-pressure seed. History: SIMULATOR_CHANGELOG SS3ec.
                _P_ret_prev = PRetCell_guess.copy()
                _P_perm_prev = PPermCell_guess.copy()
                _P_ret_new, _P_perm_new = self._update_pressures(
                    PRetCell_guess, PPermCell_guess, FRet,
                    FPerm, ZRet, ZPerm, T_guess, NCells, props, R)
                # Fixed-point residual of the pressure profile, relative to the feed pressure, for the convergence
                # test below (30-Nov-2026, Fase 3 of the general review, SS3el): the flow error alone does not say the
                # pressure has settled, because the pressure moves only by alpha (down to alpha_min) per pass.
                _dP_rel = max(float(np.max(np.abs(_P_ret_new - _P_ret_prev))),
                              float(np.max(np.abs(_P_perm_new - _P_perm_prev)))) / float(self.feed.pressure)
                if iter_fugacity > 0:
                    PRetCell_guess = (1.0 - alpha) * _P_ret_prev + alpha * _P_ret_new
                    PPermCell_guess = (1.0 - alpha) * _P_perm_prev + alpha * _P_perm_new
                else:
                    PRetCell_guess, PPermCell_guess = _P_ret_new, _P_perm_new
            fug_ret_array, fug_perm_array = self._fugacities(components, PRetCell_guess, PPermCell_guess,
                                                                 T_guess, ZRet, ZPerm, NCells)
            _err_q = 0.0
            if self._q_variavel():
                # State-dependent Q (SS3fd) at the state of this pass, with its phi, before the mean-state fugacities
                _err_q = self._atualiza_q(v, FRetCell_guess, FPermCell_guess, PRetCell_guess, T_guess)
                Permeance = v.Permeance
            if _seg:
                _fug_nos = (fug_ret_array, fug_perm_array)
                fug_ret_array, fug_perm_array = self._fugacidades_efetivas(
                    fug_ret_array, fug_perm_array, FRetCell_guess, FPermCell_guess, PRetCell_guess, PPermCell_guess)

            module = MassBalanceWithFugacityHFM(
                geometry=self.geometry, properties=props, R=R, T=T_guess, Permeance=Permeance,
                n_comp=n_comp, FFeed=FFeed, PFeed=PFeed, PPerm=PPerm,
                FugacityRetentate=fug_ret_array, FugacityPermeate=fug_perm_array,
                ZRet=ZRet, ZPerm=ZPerm,
                PRetCell=PRetCell_guess, PPermCell=PPermCell_guess
            )
            module.prefer_marching = getattr(self, "_prefer_marching", False)
            module.force_least_squares = getattr(self, "_force_least_squares", False)
            if _seg:
                self._configura_segunda_ordem(module, com_phi=True)
            # `march_tol` must be set on every fugacity module, which is built here inside the outer loop; before
            # SS3bl it was set once on the initial mass module and the march fell back to its standalone 1e-11.
            module.march_tol = self.MARCH_TOL_FRACTION * self.iteration_tolerance
            module.march_res_accept = self.iteration_tolerance   # acceptance of the march (SS3el)

            x0 = module.initial_guess(FRetCell_guess, FPermCell_guess)
            solver = MassBalanceSolverHFM(module)
            sol, FRetCell_fin, FPermCell_fin, info = solver.solve(x0, tol=self.solver_tolerance,
                                                                  verbose=self.verbose_least_squares)
            self._solver_paths.add(info.get('path', '?'))
            if info.get('march_exit'):
                self._march_exit = info['march_exit']


            # Error Calculation
            error_fugacity = max(
                np.max(np.abs(FRetCell_guess - FRetCell_fin)), 
                np.max(np.abs(FPermCell_guess[:-1, :] - FPermCell_fin[:-1, :]))
            )

            # Adaptive damping: faster when the error falls, slower when it rises (convergence.passo_adaptativo)
            alpha = passo_adaptativo(alpha, error_fugacity, error_prev, alpha_min, alpha_max)

            error_prev = error_fugacity

            # Relaxed update values
            FRetCell_guess = (1.0 - alpha) * FRetCell_guess + alpha * FRetCell_fin
            FPermCell_guess = (1.0 - alpha) * FPermCell_guess + alpha * FPermCell_fin

            FRetCell_guess = np.maximum(FRetCell_guess, 0.0)
            FPermCell_guess = np.maximum(FPermCell_guess, 0.0)

            # Output variables actualization
            FugacityRet = module.last_FugacityRet
            FugacityPerm = module.last_FugacityPerm
            if _seg:
                # per-node report; the linear solve returns the mean-state values at the volume positions
                FugacityRet, FugacityPerm = _fug_nos
            PRetCell_fin = PRetCell_guess.copy()
            PPermCell_fin = PPermCell_guess.copy()

            # Verify convergence
            _hist.append(float(error_fugacity))
            # With pressure drop the pressure profile must have settled too (SS3el); _dP_rel is defined above.
            # With a state-dependent membrane Q must have settled too (SS3fd); with a fixed Q, _err_q = 0.
            if error_fugacity < self.iteration_tolerance and (
                    not self.pressure_drop or _dP_rel < self.iteration_tolerance) and _err_q < self.iteration_tolerance:
                self._outer_diag = {"branch": _ramo, "exit": "converged",
                                    "iters": len(_hist)}
                if self._q_variavel():
                    self._outer_diag["permeance_error"] = _err_q
                break
        else:
            _lab, _st = self._classify_outer(_hist)
            self._outer_diag = {"branch": _ramo, "exit": _lab, **_st}
            raise SimulationNotConverged(
                f"Branch {_ramo} ({_nome_ramo}) não convergiu [{_lab}]: "
                f"erro={error_fugacity:.3e} >= tol={self.iteration_tolerance:.3e} "
                f"após {self.max_num_iterations} iterações."
            )
        _guarda(v, locals(), (
            'FPerm', 'FPermCell_fin', 'FPermCell_guess', 'FRet', 'FRetCell_fin', 'FRetCell_guess', 'FugacityPerm',
            'FugacityRet', 'PPermCell_fin', 'PPermCell_guess', 'PRetCell_fin', 'PRetCell_guess', 'ZPerm', 'ZRet', '_fug_nos',
            '_lab', '_st', 'alpha', 'error_fugacity', 'error_prev', 'info', 'module', 'solver', 'x0',
        ))

    def _ramo_queda_de_pressao(self, v):
        """Branch 2 of the outer loop (pressure drop without fugacity): damped fixed point on the pressure profile, with
        an inexact inner solve. Raises SimulationNotConverged after max_num_iterations passes.

        Reads from v: FPermCell_guess, FRetCell_guess, NCells, PPermCell_guess, PRetCell_guess, R, T_guess, _hist, alpha_max,
        alpha_min, error_pressure, module, props.
        Writes to v: FPerm, FPermCell_fin, FPermCell_guess, FRet, FRetCell_fin, FRetCell_guess, PPermCell_fin,
        PPermCell_guess, PRetCell_fin, PRetCell_guess, ZPerm, ZRet, _lab, _st, alpha, error_pressure, info, solver, x0."""
        (FPermCell_guess, FRetCell_guess, NCells, PPermCell_guess, PRetCell_guess, R, T_guess, _hist, alpha_max, alpha_min,
         error_pressure, module, props,) = _le(v, (
            'FPermCell_guess', 'FRetCell_guess', 'NCells', 'PPermCell_guess', 'PRetCell_guess', 'R', 'T_guess', '_hist',
            'alpha_max', 'alpha_min', 'error_pressure', 'module', 'props',
        ))
        error_prev_p = np.inf
        alpha = 0.30  # reset on every outer pass
        # Inexact inner solve: the inner partial-pressure fixed point is
        # only converged to a fraction of the CURRENT outer error, since
        # the outer loop damps its result by alpha and re-solves anyway.
        # Both bounds are multiples of `iteration_tolerance` (scaled by
        # the feed, as the inner error is absolute on flows). The floor
        # keeps the inner solve inside the outer criterion, making the
        # scheme asymptotically exact.
        _tol_unit = self.iteration_tolerance * self._f_scale
        _inner_floor = self.INNER_TOL_FLOOR_FACTOR * _tol_unit
        _inner_cap = self.INNER_TOL_RELAX_FACTOR * _tol_unit
        module.inner_tol = _inner_cap
        # The inexact inner solve does not bias the answer beyond the
        # outer tolerance, but it does change WHICH point inside the
        # outer tolerance ball is reached. So once the outer loop meets
        # its criterion, do one extra pass with an exact inner solve and
        # require the criterion again -- this "polish" costs ~1 inner
        # solve out of hundreds and removes the discrepancy.
        _polished = False
        # The Anderson acceleration of this loop was removed on 28-Nov-2026 (decision D17, SIMULATOR_CHANGELOG SS3ei):
        # the relaxation target is the plain Picard image of the pressure update.
        for iter_pressure in range(self.max_num_iterations):
            _deadline.check()   # per-candidate wall-clock budget
            FRet, FPerm, ZRet, ZPerm = self._get_stream_compositions(FRetCell_guess, FPermCell_guess)

            # Damped pressure update: relax newly computed pressures
            # toward the previous ones (the raw Picard update with no
            # relaxation produces a limit cycle on the P<->F coupling).
            PRet_old = PRetCell_guess.copy()
            PPerm_old = PPermCell_guess.copy()
            PRet_new, PPerm_new = self._update_pressures(PRetCell_guess.copy(), PPermCell_guess.copy(), FRet,
                                                         FPerm, ZRet, ZPerm, T_guess, NCells, props, R)

            PRetCell_guess = (1.0 - alpha) * PRet_old + alpha * PRet_new
            PPermCell_guess = (1.0 - alpha) * PPerm_old + alpha * PPerm_new

            FRetCell_guess = np.maximum(FRetCell_guess, 0.0)
            FPermCell_guess = np.maximum(FPermCell_guess, 0.0)

            module.PRetCell = PRetCell_guess
            module.PPermCell = PPermCell_guess
            _err_q = 0.0
            if self._q_variavel():
                # State-dependent Q (SS3fd) at the state of this pass
                _err_q = self._atualiza_q(v, FRetCell_guess, FPermCell_guess, PRetCell_guess, T_guess)
                module.Permeance = v.Permeance

            x0 = module.initial_guess(FRetCell_guess, FPermCell_guess)
            solver = MassBalanceSolverHFM(module)
            sol, FRetCell_fin, FPermCell_fin, info = solver.solve(x0, tol=self.solver_tolerance,
                                                                  verbose=self.verbose_least_squares)
            self._solver_paths.add(info.get('path', '?'))
            if info.get('march_exit'):
                self._march_exit = info['march_exit']


            error_pressure = max(np.max(np.abs(FRetCell_guess - FRetCell_fin)),
                                 np.max(np.abs(FPermCell_guess[:-1, :] - FPermCell_fin[:-1, :])))

            # Tighten the inner tolerance as the outer error falls. Once
            # the polishing pass has switched the inner solve to exact,
            # it stays exact (degrades gracefully to the old scheme).
            if not _polished:
                module.inner_tol = float(np.clip(
                    self.INNER_TOL_FRACTION * error_pressure,
                    _inner_floor, _inner_cap))

            # Adaptive damping (same schedule as the fugacity branches, convergence.passo_adaptativo)
            alpha = passo_adaptativo(alpha, error_pressure, error_prev_p, alpha_min, alpha_max)
            error_prev_p = error_pressure

            # Relaxed flow update
            FRetCell_guess = (1.0 - alpha) * FRetCell_guess + alpha * FRetCell_fin
            FPermCell_guess = (1.0 - alpha) * FPermCell_guess + alpha * FPermCell_fin

            FRetCell_guess = np.maximum(FRetCell_guess, 0.0)
            FPermCell_guess = np.maximum(FPermCell_guess, 0.0)

            PRetCell_fin = PRetCell_guess
            PPermCell_fin = PPermCell_guess

            _hist.append(float(error_pressure))
            # The pressure profile must have settled too, not only the flows (30-Nov-2026, Fase 3 of the general
            # review, SS3el): fixed-point residual of the pressure update relative to the feed pressure.
            _dP_rel = max(float(np.max(np.abs(PRet_new - PRet_old))),
                          float(np.max(np.abs(PPerm_new - PPerm_old)))) / float(self.feed.pressure)
            if error_pressure < self.iteration_tolerance and _dP_rel < self.iteration_tolerance and \
                    _err_q < self.iteration_tolerance:
                if _polished:
                    self._outer_diag = {"branch": 2, "exit": "converged",
                                        "iters": len(_hist)}
                    if self._q_variavel():
                        self._outer_diag["permeance_error"] = _err_q
                    break
                # Converged under the inexact inner solve: switch the
                # inner solve to exact and demand the criterion once more.
                _polished = True
                module.inner_tol = _inner_floor
        else:
            _lab, _st = self._classify_outer(_hist)
            self._outer_diag = {"branch": 2, "exit": _lab, **_st}
            raise SimulationNotConverged(
                f"Branch 2 (pressure drop) não convergiu [{_lab}]: "
                f"erro={error_pressure:.3e} >= tol={self.iteration_tolerance:.3e} "
                f"após {self.max_num_iterations} iterações."
            )
        _guarda(v, locals(), (
            'FPerm', 'FPermCell_fin', 'FPermCell_guess', 'FRet', 'FRetCell_fin', 'FRetCell_guess', 'PPermCell_fin',
            'PPermCell_guess', 'PRetCell_fin', 'PRetCell_guess', 'ZPerm', 'ZRet', '_lab', '_st', 'alpha', 'error_pressure',
            'info', 'solver', 'x0',
        ))

    def _passada_massa(self, v):
        """End of the mass pass: compositions, membrane flux, sealed end, pressure infeasibility and the results object of
        the pass. Raises PressureDropInfeasible when the clamp is still active on the converged profile.

        Reads from v: FPermCell_fin, FRetCell_fin, FugacityPerm, FugacityRet, NCells, PPermCell_fin, PRetCell_fin, Permeance,
        T_guess, _ponta_balanco, components, feed, module, n_comp.
        Writes to v: FMemb, FMembNeg, FPerm, FRet, ZMemb, ZMembNeg, ZPerm, ZRet, _ponta, k, results."""
        (FPermCell_fin, FRetCell_fin, FugacityPerm, FugacityRet, NCells, PPermCell_fin, PRetCell_fin, Permeance, T_guess,
         _ponta_balanco, components, feed, module, n_comp,) = _le(v, (
            'FPermCell_fin', 'FRetCell_fin', 'FugacityPerm', 'FugacityRet', 'NCells', 'PPermCell_fin', 'PRetCell_fin',
            'Permeance', 'T_guess', '_ponta_balanco', 'components', 'feed', 'module', 'n_comp',
        ))

        # Common to the three branches and to the mass-only balance.
        FRet, FPerm, ZRet, ZPerm = self._get_stream_compositions(FRetCell_fin, FPermCell_fin)

        FMemb_comp = np.maximum(module.last_FMemb, 0)  # clear numerical noise
        FMemb = FMemb_comp.sum(axis=1)

        # Composition of the permeating flux, per cell. Where nothing permeates (FMemb[k] = 0, common on narrow-bore
        # candidates, and always at node 0) the composition is undefined and irrelevant: the energy balance uses it
        # only through FMemb[k]*hMemb[k]. The local retentate composition is used there, the physical limit and a
        # valid composition for the property call. It used to be 0/0 = NaN (and an all-zero row at node 0), which
        # crashed CoolProp several frames later and aborted whole runs. History: SIMULATOR_CHANGELOG SS3ec.
        ZMemb = np.zeros((NCells+1, n_comp))
        for k in range(NCells+1):
            if np.isfinite(FMemb[k]) and FMemb[k] > 0.0:
                ZMemb[k] = FMemb_comp[k] / FMemb[k]
            else:
                ZMemb[k] = ZRet[k]

        # Counter-permeation (01-Dec-2026, SS3em): the backward part of the flux, M_i < 0, from the permeate to the
        # retentate. The mass balance always carried it (signed M); until now the energy and the result dropped it with
        # the clip above. Below CONTRA_TOL_REL times the inlet flow it is round-off of the linear solves and stays out,
        # so a pass without counter-permeation runs exactly the former equations (FMembNeg = None).
        _Mneg = np.maximum(-np.asarray(module.last_FMemb, dtype=float), 0.0)
        _Mneg[_Mneg <= self.CONTRA_TOL_REL * float(np.sum(FRet[0]))] = 0.0
        FMembNeg = None
        ZMembNeg = None
        if np.any(_Mneg > 0.0):
            FMembNeg = _Mneg.sum(axis=1)
            ZMembNeg = np.zeros((NCells+1, n_comp))
            for k in range(NCells+1):
                if FMembNeg[k] > 0.0:
                    ZMembNeg[k] = _Mneg[k] / FMembNeg[k]
                else:
                    ZMembNeg[k] = ZPerm[max(k-1, 0)]   # unused (F-[k] = 0); a valid composition for the property call

        # Sealed end, second order with FECHAMENTO_PONTA = 'balanco' (03-Nov-2026, SS3dj). F_P[N] = 0 leaves node N
        # without a composition of its own (0/0), and `_get_stream_compositions` copies that of node N - 1, the mean
        # flux of the last volume. The physical permeate composition at z = L is that of the LOCAL tip flux,
        # y_i = J_i / sum J (the limit of F_P,i / F_P as F_P -> 0); it goes to ZPerm[N], where U of the last volume,
        # the tip energy balance and the result read it. The mass balance does not read ZPerm[N] (decision of 27-Oct).
        # Without the energy balance none of this is used.
        _ponta = None
        if _ponta_balanco and self.energy:
            try:
                _ponta = self._ponta_fechada(components, ZRet, PRetCell_fin, PPermCell_fin, T_guess, NCells,
                                             Permeance)
            except SimulationTimeout:
                raise
            except Exception:
                _ponta = None
            if _ponta is None:
                self._ponta_recuos += 1      # no positive flux at the tip: extrapolation in this pass
            else:
                ZPerm = np.array(ZPerm, dtype=float, copy=True)
                ZPerm[NCells] = _ponta["y"]

        # -------------------------------------------------------------
        # Pressure feasibility on the CONVERGED profile
        # -------------------------------------------------------------
        # Only now are the flows trustworthy, so only now is the pressure
        # drop they imply trustworthy. During the iteration the pressure was
        # merely CLAMPED (never used to reject), because early iterates carry
        # near-feed flows and therefore the largest pressure drop of the whole
        # history -- rejecting there would trim viable high-stage-cut
        # candidates.
        #
        # `_pressure_violated` is reset at the top of every _update_pressures
        # call, so its value now refers to the CONVERGED evaluation: P^2 <= 0,
        # P_R <= 0 or a non-finite pressure there means the momentum equation
        # has no positive-pressure solution, and the candidate is infeasible.
        # Since 17-Dec-2026 (task 88, SS3fb) P_R <= P_P is not a violation and
        # P_P above the feed is only an iterate clamp (checked at the gate).
        if self.pressure_drop and getattr(self, "_pressure_violated", False):
            PRf = np.asarray(PRetCell_fin, dtype=float)
            PPf = np.asarray(PPermCell_fin, dtype=float)
            raise PressureDropInfeasible(
                f"Queda de pressão excede a pressão disponível na solução CONVERGIDA: "
                f"a equação de momento não tem solução de pressão positiva (P^2 <= 0) ou o "
                f"permeado passou da pressão de alimentação (PFeed={PRf[0]/1e5:.1f} bar, "
                f"menor P_R={np.nanmin(PRf)/1e5:.2f} bar, maior P_P={np.nanmax(PPf)/1e5:.2f} bar)."
            )

        results = SimulatorResultsHFM()
        results.NCells = NCells
        results.z = np.linspace(0, self.geometry.LHidraulic, NCells+1)
        results.components = components
        results.case_name = ("simulation", "case")

        results.FRet = FRet * self.geometry.NumberOfTubesInParallel
        results.FPerm = FPerm * self.geometry.NumberOfTubesInParallel
        results.ZRet = ZRet
        results.ZPerm = ZPerm
        results.PRetCell = PRetCell_fin
        results.PPermCell = PPermCell_fin

        # Membrane fluxes on the same basis as FRet and FPerm (all tubes in parallel); until 04-Oct-2026 they were per
        # tube while the flows were multiplied (code review B13; one tube in every scenario).
        # 01-Dec-2026 (SS3em): with counter-permeation, FMemb_comp is the signed flux M_i and FMemb its sum (net flux);
        # ZMemb stays the composition of the forward part. Without it, the same numbers as before.
        _FMc = FMemb_comp if FMembNeg is None else FMemb_comp - _Mneg
        results.FMemb = _FMc.sum(axis=1) * self.geometry.NumberOfTubesInParallel if FMembNeg is not None \
            else FMemb * self.geometry.NumberOfTubesInParallel
        results.FMemb_comp = _FMc * self.geometry.NumberOfTubesInParallel
        results.ZMemb = ZMemb

        results.Permeance = self._q_atual()   # (nc,) fixed; (NCells+1, nc) with a state-dependent membrane (volumes, tip)
        results.viscosity = feed.viscosity
        results.molecularweight = feed.molecularweight
        results.FugacityRet = FugacityRet
        results.FugacityPerm = FugacityPerm
        _guarda(v, locals(), (
            'FMemb', 'FMembNeg', 'FPerm', 'FRet', 'ZMemb', 'ZMembNeg', 'ZPerm', 'ZRet', '_ponta', 'k', 'results',
        ))

    def _passada_energia(self, v):
        """Section 5 of the outer loop: energy balance of one pass (Newton in EnergyBalanceSolverHFM, damped update of T).
        Returns True when the temperature converged (the former break). A RuntimeError of the energy Newton propagates.

        Reads from v: FMemb, FPerm, FRet, NCells, PPermCell_fin, PRetCell_fin, TFeed, T_guess, ZMemb, ZPerm, ZRet, _ponta, _seg,
        alpha_energy, components, error_prev_energy, results.
        Writes to v: T_guess, alpha_energy, energy_solver, error, error_prev_energy, k, thermo_membrane, thermo_permeate,
        thermo_retentate."""
        (FMemb, FPerm, FRet, NCells, PPermCell_fin, PRetCell_fin, TFeed, T_guess, ZMemb, ZPerm, ZRet, _ponta, _seg,
         alpha_energy, components, error_prev_energy, results, FMembNeg, ZMembNeg,) = _le(v, (
            'FMemb', 'FPerm', 'FRet', 'NCells', 'PPermCell_fin', 'PRetCell_fin', 'TFeed', 'T_guess', 'ZMemb', 'ZPerm', 'ZRet',
            '_ponta', '_seg', 'alpha_energy', 'components', 'error_prev_energy', 'results', 'FMembNeg', 'ZMembNeg',
        ))
        # Reuse the CoolProp property objects across outer iterations
        # (updating P/T/Z in place) instead of rebuilding them each pass.
        _fg = bool(self.force_phase)
        thermo_retentate = self._thermo_reuse("_thermo_ret_cache", components, PRetCell_fin, T_guess[:NCells+1], ZRet, _fg, NCells)
        thermo_permeate = self._thermo_reuse("_thermo_perm_cache", components, PPermCell_fin, T_guess[NCells+1:], ZPerm, _fg, NCells)
        if _seg:
            # enthalpy of the flux of each volume at the mean state: mean retentate pressure (the mean temperature enters
            # the energy residual), with the same mean as the driving force
            from .segunda_ordem import media_pressao
            _PRm = np.array(PRetCell_fin, dtype=float, copy=True)
            _PRm[1:] = media_pressao(_PRm[:-1], _PRm[1:], self.media_P_axial)
            _TRm = np.array(T_guess[:NCells+1], dtype=float, copy=True)
            _TRm[1:] = 0.5 * (_TRm[:-1] + _TRm[1:])
            thermo_membrane = self._thermo_reuse("_thermo_memb_cache", components, _PRm, _TRm, ZMemb, _fg, NCells,
                                                 com_transporte=False)
        else:
            thermo_membrane = self._thermo_reuse("_thermo_memb_cache", components, PRetCell_fin, T_guess[:NCells+1], ZMemb, _fg, NCells,
                                                 com_transporte=False)

        Ucalculated = UCalculation(geom=self.geometry, support_porosity=self.SUPPORT_POROSITY,
                                   k_polymer=self.K_POLYMER)

        # None computes U; a number, zero included (adiabatic membrane), is used as given.
        if self.heat_transfer_coef is not None:
            # AREA_SEG is per-segment (length NCells); UA is per-node
            # (length NCells+1). Map segment areas to nodes by repeating
            # the last segment for the closed end. In the uniform-mesh
            # case this reproduces the previous scalar behaviour exactly.
            _area_node = area_da_celula_por_no(self.geometry.AREA_SEG)
            UA = _area_node * self.heat_transfer_coef
        else:
            UA = None

        _ponta_e = None
        if _ponta is not None:
            # state of the tip gas on the retentate side, for h_M(T_R[N], P_R[N], y_tip)
            _th_ponta = self._thermo_reuse("_thermo_ponta_cache", components,
                                           np.array([PRetCell_fin[NCells]], dtype=float),
                                           np.array([T_guess[NCells]], dtype=float),
                                           np.asarray(_ponta["y"], dtype=float)[None, :], _fg, 0,
                                           com_transporte=False)
            _ponta_e = {"J": _ponta["S"], "thermo": _th_ponta}

        # Counter-permeation (01-Dec-2026, SS3em): state of the backward flux, at the permeate side of each volume
        # (upwind: permeate node k-1; second order: mean permeate pressure and temperature of the volume). The energy
        # balance sets the temperature at every Newton step; here only P and Z matter.
        thermo_contra = None
        if FMembNeg is not None:
            _PPc = np.array(PPermCell_fin, dtype=float, copy=True)
            _TPc = np.array(T_guess[NCells+1:], dtype=float, copy=True)
            if _seg:
                from .segunda_ordem import media_pressao
                _PPc[1:] = media_pressao(_PPc[:-1], _PPc[1:], self.media_P_axial)
                _TPc[1:] = 0.5 * (_TPc[:-1] + _TPc[1:])
            else:
                _PPc[1:] = _PPc[:-1].copy()
                _TPc[1:] = _TPc[:-1].copy()
            thermo_contra = self._thermo_reuse("_thermo_contra_cache", components, _PPc, _TPc, ZMembNeg, _fg, NCells,
                                               com_transporte=False)

        energy_module = EnergyBalanceHFM(
            FRet=FRet, FPer=FPerm, PRet=PRetCell_fin, PPerm=PPermCell_fin,
            ZRet=ZRet, ZPerm=ZPerm, thermo_retentate=thermo_retentate,
            thermo_permeate=thermo_permeate, thermo_membrane=thermo_membrane,
            T_ret_in=TFeed, UA=UA, UCalculation=Ucalculated, FMemb=FMemb, ZMemb=ZMemb, geom=self.geometry,
            esquema=("segunda_ordem" if _seg else "upwind"), ponta=_ponta_e,
            FMembNeg=FMembNeg, thermo_contra=thermo_contra
        )

        energy_solver = EnergyBalanceSolverHFM(energy_module)
        T_guess = T_guess.copy()
        energy_results = energy_solver.solve(T_guess, tol=self.solver_tolerance,
                                             verbose=self.verbose_least_squares)

        T_ret_per_new = np.concatenate((energy_results["T_ret"], energy_results["T_per"]))
        error = np.max(np.abs(T_ret_per_new[:-1] - T_guess[:-1]))

        alpha_energy = passo_adaptativo(alpha_energy, error, error_prev_energy, 0.05, 1.0)
        error_prev_energy = error
        T_guess = (1 - alpha_energy) * T_guess + alpha_energy * T_ret_per_new.copy()

        results.T_ret = energy_results["T_ret"]
        results.T_per = energy_results["T_per"]

        hRet = np.zeros(NCells+1)
        hPerm = np.zeros(NCells+1)
        hMemb = np.zeros(NCells+1)

        # 25-Nov-2026 (SS3dy): through the balance's atualiza_estado, which skips a state the object is already in (the
        # retentate and permeate are at the final Newton T; the membrane, in second order, was at the mean T).
        energy_module.atualiza_estado(thermo_retentate, results.T_ret)
        energy_module.atualiza_estado(thermo_permeate, results.T_per)
        energy_module.atualiza_estado(thermo_membrane, results.T_ret)

        for k in range(NCells+1):
            hRet[k] = thermo_retentate.props[k]["bulk"]["hmolar"]
            hPerm[k] = thermo_permeate.props[k]["bulk"]["hmolar"]
            hMemb[k] = thermo_membrane.props[k]["bulk"]["hmolar"]

        results.hRet = hRet
        results.hPerm = hPerm
        results.hMemb = hMemb


        results.UA = energy_module.UA
        results.U = results.UA / area_da_celula_por_no(self.geometry.AREA_SEG)
        _guarda(v, locals(), (
            'T_guess', 'alpha_energy', 'energy_solver', 'error', 'error_prev_energy', 'k', 'thermo_membrane', 'thermo_permeate',
            'thermo_retentate',
        ))
        return error < self.ENERGY_CONVERGENCE_TOL

    def _portao_final(self, v):
        """Section 5b of the former _run_impl: final residual gate (portao.py). Raises SimulationNotConverged on a violation.

        Reads from v: FFeed, FPermCell_fin, FRetCell_fin, FugacityPerm, FugacityRet, NCells, PPermCell_fin, PRetCell_fin,
        Permeance, R, T_guess, ZPerm, ZRet, _ponta, _ponta_balanco, _seg, energy_solver, k, module, props, results.
        Writes to v: nothing."""
        (FFeed, FPermCell_fin, FRetCell_fin, FugacityPerm, FugacityRet, NCells, PPermCell_fin, PRetCell_fin, Permeance, R,
         T_guess, ZPerm, ZRet, _ponta, _ponta_balanco, _seg, energy_solver, k, module, props, results,) = _le(v, (
            'FFeed', 'FPermCell_fin', 'FRetCell_fin', 'FugacityPerm', 'FugacityRet', 'NCells', 'PPermCell_fin', 'PRetCell_fin',
            'Permeance', 'R', 'T_guess', 'ZPerm', 'ZRet', '_ponta', '_ponta_balanco', '_seg', 'energy_solver', 'k', 'module',
            'props', 'results',
        ))

        # Permeate clamp of pressure_drop.py still active on the converged profile (17-Dec-2026, task 88, SS3fb): the
        # profile does not satisfy the momentum equation, so this is non-convergence (next rung), not infeasibility.
        if self.pressure_drop and float(np.nanmax(np.asarray(PPermCell_fin, dtype=float))) >= float(self.feed.pressure):
            raise SimulationNotConverged("trava P_P <= P_alimentação ativa na solução convergida")
        # Model hypothesis (17-Dec-2026, task 88, SS3fb): the permeate flows to the outlet, F_P[k] > 0 for k < N. Measured
        # never violated in 234 candidates, extreme ones included (tools/criterio_pressao_17dez/); outside it the
        # candidate is UNRESOLVED, not infeasible.
        _FPt = np.asarray(FPermCell_fin, dtype=float)
        _FPt = _FPt.sum(axis=1) if _FPt.ndim == 2 else _FPt
        if np.any(~(_FPt[:NCells] > 0.0)):
            _kr = int(np.argmin(np.where(np.isfinite(_FPt[:NCells]), _FPt[:NCells], -np.inf)))
            raise PermeadoReverso(f"F_P <= 0 no nó {_kr}/{NCells} da solução convergida: o permeado escoaria para a ponta "
                                  f"fechada, fora da hipótese do modelo")
        # Forward flux at the sealed end (17-Dec-2026, task 88, SS3fb): the local permeate of the tip exists (y_tip), i.e.
        # sum_i fR_i / (phiP_i P_P) > 1 at node N (P_R > P_P in partial pressures). With F_P >= 0 the permeate pressure
        # is largest at the tip, so this bounds P_P along the whole module. Skipped when the retentate reaches the tip
        # with no flow (oversized modules), where the tip composition is undefined.
        _FRN = np.asarray(FRetCell_fin, dtype=float)[NCells]
        if _FRN.sum() > 1e-12 * float(np.sum(np.asarray(FRetCell_fin, dtype=float)[0])):
            from .segunda_ordem import ytip_do_retentado, q_ponta
            _phR = _phP = None
            if self.use_fugacity and getattr(self, "_phi_ret", None) is not None:
                _phR = np.asarray(self._phi_ret, dtype=float)[NCells]
                _phP = np.asarray(self._phi_perm, dtype=float)[NCells]
            if ytip_do_retentado(_FRN, PRetCell_fin[NCells], PPermCell_fin[NCells], q_ponta(Permeance), _phR,
                                 _phP)[0] is None:
                raise PermeadoReverso(f"sem fluxo para a frente na ponta fechada da solução convergida "
                                      f"(P_R={PRetCell_fin[NCells]/1e5:.2f} bar, P_P={PPermCell_fin[NCells]/1e5:.2f} bar): "
                                      f"fora da hipótese do modelo")

        # ---------------------------------------------------------
        # 5b. FINAL RESIDUAL GATE (04-Oct-2026, code review C1 and B4)
        # ---------------------------------------------------------
        # The returned state is checked against the model equations: global and per-cell mass, permeation law,
        # pressure drop and energy. Outside the limit the candidate goes to the next rung of the ladder, like any
        # non-convergence; with the ladder exhausted it is UNRESOLVED. See portao.py.
        _forca_media = None
        if _seg:
            # the permeation law of the gate at the mean state, with the final flows and pressures
            from .segunda_ordem import forca_motriz
            _fm = forca_motriz(FRetCell_fin, FPermCell_fin, PRetCell_fin, PPermCell_fin, Permeance,
                               self.geometry.AREA_SEG,
                               phiR=self._phi_ret if self.use_fugacity else None,
                               phiP=self._phi_perm if self.use_fugacity else None,
                               modo_P=self.media_P_axial, corte_rigidez=self.corte_rigidez_axial,
                               ytip_ultimo=getattr(self, "_ytip", False),
                               meio_volume=getattr(self, "_meio", False))
            _forca_media = (_fm[0], _fm[1])
        _res_fin = residuos_finais(
            self, FFeed, FRetCell_fin, FPermCell_fin, module.last_FMemb, Permeance,
            self.geometry.AREA_SEG, FugacityRet, FugacityPerm, PRetCell_fin,
            PPermCell_fin, ZRet, ZPerm, T_guess, NCells, props, R,
            bool(self.use_fugacity),
            getattr(energy_solver, "residuo_final", None) if self.energy else None,
            forca_media=_forca_media)
        if getattr(self, "_erro_q_final", None) is not None:
            _res_fin["permeancia"] = float(self._erro_q_final)     # state-dependent membrane (SS3ff)
        results.residuos_finais = _res_fin
        # Sealed end (SS3dj): which equation closed T_P[N] in the final pass, and the local tip state.
        if _seg and not self.energy:
            results.ponta_fechada = {"fechamento": "sem balanco de energia", "recuos": 0}
        elif _seg:
            if _ponta_balanco and _ponta is not None:
                results.ponta_fechada = {"fechamento": "balanco", "y": np.asarray(_ponta["y"], dtype=float),
                                         "J": np.asarray(_ponta["J"], dtype=float), "S": float(_ponta["S"]),
                                         "recuos": int(self._ponta_recuos)}
            else:
                results.ponta_fechada = {"fechamento": "extrapolacao" if not _ponta_balanco
                                         else "extrapolacao (sem fluxo positivo na ponta)",
                                         "recuos": int(self._ponta_recuos)}
        _viol = violacoes(_res_fin, getattr(self, "LIMITES_PORTAO", None))
        if _viol:
            raise SimulationNotConverged(
                "Portão de resíduo: " + ", ".join(
                    f"{k} = {v:.2e} > {lim:.0e}" for k, (v, lim) in _viol.items()))

    def _orvalho(self, v):
        """Section 6 of the former _run_impl: dew point (lazy source on the result) and dew temperatures for reporting.

        Reads from v: NCells, PPermCell_fin, PRetCell_fin, T_guess, ZPerm, ZRet, components, results, thermo_membrane,
        thermo_permeate, thermo_retentate.
        Writes to v: nothing."""
        (NCells, PPermCell_fin, PRetCell_fin, T_guess, ZPerm, ZRet, components, results, thermo_membrane, thermo_permeate,
         thermo_retentate,) = _le(v, (
            'NCells', 'PPermCell_fin', 'PRetCell_fin', 'T_guess', 'ZPerm', 'ZRet', 'components', 'results', 'thermo_membrane',
            'thermo_permeate', 'thermo_retentate',
        ))

        # ---------------------------------------------------------
        # 6. DEW-POINT CONDITION (phase stability at T - approach)
        # ---------------------------------------------------------
        # `dew_ok` is what the enumeration constraint reads. The Tdew_* arrays
        # are kept for reporting only -- they come from the PQ root-find, which
        # is unreliable near the boundary and must NOT be used to decide
        # feasibility (see MixPropertiesCoolPropHEOS.dew_temperature).
        # LAZY since 17-Sep-2026: the phase-stability test costs 62-93% of a candidate, and almost every candidate is
        # rejected earlier by a constraint that is free. So the source is installed here and the reader decides
        # whether to pay. No approximation: same value, only the moment changes. SS3bn
        if self.energy:
            # SNAPSHOT, NOT REFERENCE. `thermo_reuse` keeps the property object on the simulator and mutates it in
            # place, so a closure over `thermo_retentate` could answer about the wrong candidate if the simulator
            # instance were reused. Copies of the (small) arrays are kept and the object is rebuilt inside the check
            # (rebuilding costs nothing measurable: the cost is the PT flash). The result object also stops holding
            # CoolProp objects. SS3bp
            _inst = dict(
                componentes=list(components),
                eos=self.eospackage,
                force_gas=bool(self.force_phase),
                aprox=float(self.dew_approach_K),
                checar_perm=bool(self.check_dew_permeate),
                P_ret=np.array(PRetCell_fin, dtype=float, copy=True),
                T_ret=np.array(results.T_ret, dtype=float, copy=True),
                Z_ret=np.array(ZRet, dtype=float, copy=True),
                P_perm=np.array(PPermCell_fin, dtype=float, copy=True),
                T_perm=np.array(results.T_per, dtype=float, copy=True),
                Z_perm=np.array(ZPerm, dtype=float, copy=True),
            )
            _estabilidade = self._dew_stability

            def _avaliar_orvalho(inst=_inst, estabilidade=_estabilidade):
                """Lazy dew check on the stored copies: (ok, bad node, side). Called by SimulatorResultsHFM."""
                def _obj(P, T, Z):
                    """CoolProp property object for the stored profiles."""
                    return MixPropertiesCoolPropHEOS(
                        components=inst['componentes'], P=P, T=T, Z=Z,
                        force_gas_phase=inst['force_gas'], eos=inst['eos'])
                ok_r, bad_r = estabilidade(
                    _obj(inst['P_ret'], inst['T_ret'], inst['Z_ret']),
                    inst['T_ret'], inst['aprox'])
                if not ok_r:
                    return False, bad_r, "retentate"
                if inst['checar_perm']:
                    ok_p, bad_p = estabilidade(
                        _obj(inst['P_perm'], inst['T_perm'], inst['Z_perm']),
                        inst['T_perm'], inst['aprox'])
                    if not ok_p:
                        return False, bad_p, "permeate"
                return True, None, None

            results.set_dew_source(_avaliar_orvalho)
        else:
            results.dew_ok = True
            results.dew_bad_node = None
            results.dew_bad_side = None

        if self.calculate_dew_temperature and self.energy:
            results.Tdew_ret = thermo_retentate.dew_temperature()
            results.Tdew_per = thermo_permeate.dew_temperature()
            results.Tdew_mem = thermo_membrane.dew_temperature()
        else:
            results.Tdew_ret = T_guess[:NCells+1] * 0
            results.Tdew_per = T_guess[:NCells+1] * 0
            results.Tdew_mem = T_guess[:NCells+1] * 0

    def _hidraulica_e_chute_quente(self, v):
        """Section 7 of the former _run_impl: hydraulics at the converged state, warm-start profiles, and the result.

        Reads from v: FPerm, FRet, NCells, PPermCell_fin, PRetCell_fin, R, T_guess, ZPerm, ZRet, props, results.
        Writes to v: nothing."""
        (FPerm, FRet, NCells, PPermCell_fin, PRetCell_fin, R, T_guess, ZPerm, ZRet, props, results,) = _le(v, (
            'FPerm', 'FRet', 'NCells', 'PPermCell_fin', 'PRetCell_fin', 'R', 'T_guess', 'ZPerm', 'ZRet', 'props', 'results',
        ))

        # ---------------------------------------------------------
        # 7. HYDRAULICS AT THE CONVERGED STATE (04-Oct-2026, code review A1)
        # ---------------------------------------------------------
        # Velocity and Reynolds on both sides, node by node, so that the constraint function checks (52)-(53) and
        # (45)-(46) on the profile and not only through the bounds of the cuts. Temperature: from the energy balance
        # when it runs, otherwise the one the model used (T_guess). See hidraulica.py.
        if self.energy and results.T_ret is not None and results.T_per is not None:
            _T_ret_h = np.asarray(results.T_ret, dtype=float)
            _T_per_h = np.asarray(results.T_per, dtype=float)
        else:
            _T_ret_h = np.asarray(T_guess[:NCells+1], dtype=float)
            _T_per_h = np.asarray(T_guess[NCells+1:], dtype=float)
        _hid = perfis_hidraulicos(self, props, R, FRet, FPerm, ZRet, ZPerm,
                                  PRetCell_fin, PPermCell_fin, _T_ret_h, _T_per_h)
        results.v_ret = _hid["v_ret"]
        results.v_perm = _hid["v_perm"]
        results.Re_ret = _hid["Re_ret"]
        results.Re_perm = _hid["Re_perm"]



        try:
            _FRetc = FRet[:, None] * ZRet
            _FPermc = FPerm[:, None] * ZPerm
            if self.energy and results.T_ret is not None and results.T_per is not None:
                _Tws = np.concatenate((np.asarray(results.T_ret, float),
                                       np.asarray(results.T_per, float)))
            else:
                _Tws = T_guess.copy()
            results.warm_start = {
                "FRet": np.ascontiguousarray(_FRetc),
                "FPerm": np.ascontiguousarray(_FPermc),
                "PRet": np.ascontiguousarray(PRetCell_fin),
                "PPerm": np.ascontiguousarray(PPermCell_fin),
                "T": np.ascontiguousarray(_Tws),
                # Normalized node positions of THIS candidate's mesh, so a later
                # candidate with a different (possibly adaptive) mesh can
                # interpolate these profiles correctly.
                "zeta": np.ascontiguousarray(
                    self.geometry.z_nodes / self.geometry.LHidraulic),
            }
            results.N_adapt = getattr(self, "_N_adapt", NCells)
            results.solver_paths = sorted(getattr(self, "_solver_paths", set()))
            # How the outer loop terminated, and how each marching phase did.
            # These are the two things that were invisible while a period-2
            # limit cycle and a fixed-length inner loop both went unnoticed.
            results.outer_diag = getattr(self, "_outer_diag", None)
            results.march_exit = getattr(self, "_march_exit", None)
        except Exception:
            results.warm_start = None




        return results

