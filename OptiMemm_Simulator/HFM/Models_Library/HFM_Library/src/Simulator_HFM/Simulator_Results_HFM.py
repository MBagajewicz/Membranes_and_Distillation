#region Title: SimulatorResultHFM
#Nature: Results generator
#Methodology: Uses results of simulation and generate output methods to be used by HFM-Simulator
##################################################################################################################
#VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#0.0       13-May-2025    Diego Gabriel Oliva            Commented
#0.0       24-Oct-2025    Dego Oliva + Qwen              Unified Mass & Energy in a single Excel sheet, added 0-filling for missing energy data
#0.2       24-Oct-2025    Dego Oliva + Qwen              Removed top metadata rows. Added Case, Discretizations, and Components as repeated columns at the start.
#0.3       17-Sep-2026    Joao Tupinamba                 dew_ok, dew_bad_node and dew_bad_side became LAZY, evaluated on first
#                                                         access via set_dew_source. The phase-stability test costs 62-93% of a
#                                                         candidate and in the real evaluation order almost every candidate is
#                                                         rejected earlier by a free constraint. New read-only dew_avaliado flag
#                                                         so diagnostics never report an omission as a verdict. SS3bn
#0.4       17-Dec-2026    Joao Tupinamba                 Export message in ASCII: the emoji stopped a run whose output was
#                                                         redirected to a file on Windows (UnicodeEncodeError, cp1252)
##################################################################################################################
#endregion

import os
import numpy as np
from openpyxl import Workbook, load_workbook

from Common.Streams.Streams import Stream

class SimulatorResultsHFM:
    """
    Container for all simulation results.
    Stores geometry, mass model variables, and energy model variables.
    Provides export utilities and component-based accessors.
    """

    def __init__(self):
        """Empty results; the simulator fills the profiles (per node, all tubes in parallel) and the diagnostics."""
        # -----------------------------
        # geometry & general
        # -----------------------------
        self.NCells: int = 0
        self.z: np.ndarray = np.array([])
        self.components: list = []
        self.case_name: tuple = ("simulation", "case")

        # -----------------------------
        # mass model
        # -----------------------------
        self.FRet: np.ndarray = np.array([])
        self.FPerm: np.ndarray = np.array([])
        self.ZRet: np.ndarray = np.array([])
        self.ZPerm: np.ndarray = np.array([])
        self.PRetCell: np.ndarray = np.array([])
        self.PPermCell: np.ndarray = np.array([])
        self.FMemb: np.ndarray = np.array([])
        self.FMemb_comp: np.ndarray = np.array([])
        self.ZMemb: np.ndarray = np.array([])
        self.FugacityRet: np.ndarray = np.array([])
        self.FugacityPerm: np.ndarray = np.array([])

        # -----------------------------
        # energy model
        # -----------------------------
        self.T_ret: np.ndarray = np.array([])
        self.T_per: np.ndarray = np.array([])
        self.hRet: np.ndarray = np.array([])
        self.hPerm: np.ndarray = np.array([])
        self.hMemb: np.ndarray = np.array([])
        self.UA: np.ndarray = np.array([])
        self.U: np.ndarray = np.array([])
        # Second order (03-Nov-2026, SS3dj): equation that closed T_P[N] and local state of the sealed end,
        # {'fechamento', 'y', 'J', 'S', 'recuos'}; None in upwind. A dict, so it stays out of the golden master by construction.
        self.ponta_fechada = None

        # -----------------------------
        # hidraulica no estado convergido (04-Out-2026, revisao A1; hidraulica.py)
        # -----------------------------
        self.v_ret: np.ndarray = np.array([])     # superficial shell velocity [m/s], per node
        self.v_perm: np.ndarray = np.array([])    # bore velocity [m/s], per node
        self.Re_ret: np.ndarray = np.array([])    # shell Reynolds number, per node
        self.Re_perm: np.ndarray = np.array([])   # bore Reynolds number, per node

        # Ladder rungs that produced solutions ('cumulative_sum', 'fixed_point', 'marching',
        # 'least_squares'). The fast paths fail silently and fall through, so
        # this is the only record that a result came from the last-resort solver.
        self.solver_paths: list = []

        # Ladder rung that returned this result (25-Nov-2026, SS3dy): 'cumulative_sum' (rung 1, fixed point with the
        # mass balance by cumulative sum; called 'LU' until 03-Dec-2026), 'marching' or 'least_squares'. None when
        # there was no result (time budget or error). 'escada esgotada' (infeasible by pressure on a non-converged
        # iterate) no longer exists since 03-Dec-2026 (task 15). retentativa_fria: the result came from the last
        # attempt, from a cold start. phi_cada_passada: the whole ladder was redone with phi at every pass of the mass
        # loop.
        self.degrau = None
        self.retentativa_fria: bool = False
        self.phi_cada_passada: bool = False

        # Outcome flags. `feasible = False` alone does NOT mean "proven
        # infeasible": `timed_out` and `errored` both mean the candidate could
        # not be EVALUATED, which says nothing about its feasibility. Anything
        # downstream that rejects candidates must distinguish the two, and both
        # sets must be re-run before an enumeration result is trusted.
        self.feasible: bool = True
        self.timed_out: bool = False
        self.errored: bool = False
        self.infeasible_reason: str = ""

        # Dew-point condition, decided by the phase-stability test in the
        # simulator. This is what the enumeration constraint must read; the
        # Tdew_* arrays below come from the PQ root-find and are for reporting.
        #
        # LAZY since 17-Sep-2026. The test costs 62-93% of a candidate (`single_phase_at`, SS3bn), and almost every
        # candidate is rejected earlier by a free constraint (first 14 of S4: all 14 rejected on the specification,
        # 88.9% of the time spent on a dew check none needed). The check runs on FIRST ACCESS, and the constraint layer
        # only reads it after the cheap ones pass. No approximation: same value, same verdict, only the moment changes.
        self._dew_ok = None          # None = not evaluated yet
        self._dew_bad_node = None
        self._dew_bad_side = None
        self._dew_fonte = None       # callable installed by the simulator
        self.Tdew_ret: np.ndarray = np.array([])
        self.Tdew_per: np.ndarray = np.array([])
        self.Tdew_mem: np.ndarray = np.array([])

        # Physical Properties & Membrane
        self.Permeance = None
        self.viscosity = None
        self.molecularweight = None

    # ==========================================
    # DERIVED QUANTITIES & ACCESSORS
    # ==========================================

    # ------------------------------------------------------------------
    # Dew point, evaluated on first access
    # ------------------------------------------------------------------
    def set_dew_source(self, fonte):
        """Install the callable that evaluates the dew point; it returns (ok, node, side)."""
        self._dew_fonte = fonte

    def _garantir_orvalho(self):
        """Evaluate the dew point once, through the installed source, on first need."""
        if self._dew_ok is None and self._dew_fonte is not None:
            ok, no, lado = self._dew_fonte()
            self._dew_ok = bool(ok)
            self._dew_bad_node = no
            self._dew_bad_side = lado
        elif self._dew_ok is None:
            # No source installed (energy balance off, or a result built by hand): passed by default, as before.
            self._dew_ok = True

    def verificar_orvalho(self):
        """Force the dew-point evaluation and return (ok, node, side).

        For STANDALONE use of the simulator. In the enumeration the constraint layer reads `dew_ok` itself, after the
        free constraints pass; a single simulation does not go through there and calls this instead.
        """
        self._garantir_orvalho()
        return self._dew_ok, self._dew_bad_node, self._dew_bad_side

    @property
    def dew_avaliado(self) -> bool:
        """True if the phase test HAS been done for this candidate.

        A candidate rejected by a cheap constraint never pays for the dew point, so its `dew_ok` is an omission, not a
        verdict. Reading this flag does NOT trigger the computation.
        """
        return self._dew_ok is not None

    @property
    def dew_ok(self) -> bool:
        """True if every node is clear of the dew point (evaluated on first access)."""
        self._garantir_orvalho()
        return self._dew_ok

    @dew_ok.setter
    def dew_ok(self, valor):
        """Set the verdict directly (results built without a source)."""
        self._dew_ok = bool(valor)

    @property
    def dew_bad_node(self):
        """First node that failed the dew test, or None (evaluated on first access)."""
        self._garantir_orvalho()
        return self._dew_bad_node

    @dew_bad_node.setter
    def dew_bad_node(self, valor):
        """Set the failing node directly."""
        self._dew_bad_node = valor

    @property
    def dew_bad_side(self):
        """Side that failed the dew test ('retentate' or 'permeate'), or None (evaluated on first access)."""
        self._garantir_orvalho()
        return self._dew_bad_side

    @dew_bad_side.setter
    def dew_bad_side(self, valor):
        """Set the failing side directly."""
        self._dew_bad_side = valor

    @property
    def stage_cut(self):
        """Stage cut: fraction of the feed (total molar flow) that leaves in the permeate, 1 - F_R,out / F_feed."""
        if self.FRet is None or len(self.FRet) == 0:
            return None
        return 1 - self.FRet[-1] / self.FRet[0]

    @property
    def recovery(self):
        """Old name of `stage_cut`, kept as an alias (it is the stage cut, not a component recovery; 04-Oct-2026)."""
        return self.stage_cut

    def _comp_index(self, comp):
        """Resolve component index from name or int."""
        if isinstance(comp, int):
            if comp < 0 or comp >= len(self.components):
                raise IndexError(f"Component index {comp} out of range (0-{len(self.components)-1})")
            return comp
        if isinstance(comp, str):
            if comp not in self.components:
                raise ValueError(f"Component '{comp}' not found. Available: {self.components}")
            return self.components.index(comp)
        raise TypeError("Component must be name (str) or index (int)")

    def component_flux(self, comp):
        """Membrane flux profile for a component."""
        return self.FMemb_comp[:, self._comp_index(comp)]

    def retentate_composition(self, comp):
        """Retentate composition profile for a component."""
        return self.ZRet[:, self._comp_index(comp)]

    def permeate_composition(self, comp):
        """Permeate composition profile for a component."""
        return self.ZPerm[:, self._comp_index(comp)]

    def component_retentate_flow(self, comp):
        """Component flow rate profile in retentate."""
        return self.FRet * self.ZRet[:, self._comp_index(comp)]

    def component_permeate_flow(self, comp):
        """Component flow rate profile in permeate."""
        return self.FPerm * self.ZPerm[:, self._comp_index(comp)]

    def list_components(self):
        """Return list of components."""
        return self.components

    def outlet(self, side="retentate"):
        """Return outlet stream as Stream object."""
        if side == "retentate":
            return Stream(
                flow=self.FRet[-1], composition=self.ZRet[-1], pressure=self.PRetCell[-1],
                temperature=self.T_ret[-1] if len(self.T_ret) > 0 else None,
                components=self.components, viscosity=self.viscosity, molecularweight=self.molecularweight
            )
        if side == "permeate":
            return Stream(
                flow=self.FPerm[0], composition=self.ZPerm[0], pressure=self.PPermCell[0],
                temperature=self.T_per[0] if len(self.T_per) > 0 else None,
                components=self.components, viscosity=self.viscosity, molecularweight=self.molecularweight
            )
        raise ValueError("side must be 'retentate' or 'permeate'")

    # ==========================================
    # EXCEL EXPORT HELPERS (Boundary handling)
    # ==========================================

    def _get_ret_flow(self, k, i):
        """Retentate flow of component i at node k [mol/s], for the Excel export."""
        return round(float(self.FRet[k] * self.ZRet[k, i]), 6)

    def _get_perm_flow(self, k, i):
        """Permeate flow of component i at node k [mol/s], for the Excel export."""
        return round(float(self.FPerm[k] * self.ZPerm[k, i]), 6) if k < self.NCells else ""

    def _get_ret_fug(self, k, i):
        """Retentate fugacity of component i at node k [Pa], for the Excel export."""
        return float(self.FugacityRet[k, i]) if k > 0 else ""

    def _get_perm_fug(self, k, i):
        """Permeate fugacity of component i at node k [Pa], for the Excel export."""
        return float(self.FugacityPerm[k, i]) if k < self.NCells else ""

    def _get_perm_tot(self, k):
        """Total permeate flow at node k [mol/s], for the Excel export."""
        return round(float(self.FPerm[k]), 6) if k < self.NCells else ""

    def _get_perm_comp(self, k, i):
        """Permeate mole fraction of component i at node k, for the Excel export."""
        return float(self.ZPerm[k, i]) if k < self.NCells else ""

    # ==========================================
    # HEADER & ROW BUILDERS
    # ==========================================

    def _build_header(self, n_comp: int) -> list:
        """Builds the unified header row."""
        header = ["Case", "Discretizations", "Components", "Elapsed Time [s]", "z [m]", "F_tot [mol/s]"]

        # Mass: Retentate
        for i in range(n_comp): header.append(f"FRet_{i}")
        for i in range(n_comp): header.append(f"ZRet[{i}]")
        header.append("PRet [Pa]")
        for i in range(n_comp): header.append(f"FugacityRet[{i}] [Pa]")

        # Mass: Permeate
        header.append("FPerm_tot [mol/s]")
        for i in range(n_comp): header.append(f"FPerm_{i}")
        for i in range(n_comp): header.append(f"ZPerm[{i}]")
        header.append("PPerm [Pa]")
        for i in range(n_comp): header.append(f"FugacityPerm[{i}] [Pa]")

        # Mass: Membrane
        header.append("FMemb_tot [mol/s]")
        for i in range(n_comp): header.append(f"FMemb_{i}")
        for i in range(n_comp): header.append(f"ZMemb[{i}]")

        # Energy
        header += ["hRet", "hPerm", "hMemb", "T_ret", "T_per", "Q_cond",
                    "Tdew_ret", "Tdew_per", "Tdew_mem"]

        return header

    def _build_row(self, k: int, n_comp: int, N: int, case_str: str, disc_str, comp_str: str, has_energy: bool, elapsed_time) -> list:
        """Builds a single data row for node k."""
        z_val = round(float(self.z[k]), 6) if self.z is not None and len(self.z) > k else k

        row = [case_str, disc_str, comp_str, elapsed_time, z_val, round(float(self.FRet[k]), 6)]

        # 1. Retentate Mass Data
        for i in range(n_comp): row.append(self._get_ret_flow(k, i))
        for i in range(n_comp): row.append(float(self.ZRet[k, i]))
        row.append(float(self.PRetCell[k]))
        for i in range(n_comp): row.append(self._get_ret_fug(k, i))

        # 2. Permeate Mass Data
        row.append(self._get_perm_tot(k))
        for i in range(n_comp): row.append(self._get_perm_flow(k, i))
        for i in range(n_comp): row.append(self._get_perm_comp(k, i))
        row.append(float(self.PPermCell[k]))
        for i in range(n_comp): row.append(self._get_perm_fug(k, i))

        # 3. Membrane Mass Data
        row.append(float(self.FMemb[k]))
        for i in range(n_comp): row.append(float(self.FMemb_comp[k, i]))
        for i in range(n_comp): row.append(float(self.ZMemb[k, i]))

        # 4. Energy Data
        if has_energy:
            h_ret = float(self.hRet[k])
            h_perm = float(self.hPerm[k])
            h_memb = float(self.hMemb[k])
            t_ret = float(self.T_ret[k])
            t_per = float(self.T_per[k]) if k < N else ""
            q_cond = float(self.UA[k] * (self.T_ret[k] - self.T_per[k-1])) if k > 0 else ""
            tdew_ret = float(self.Tdew_ret[k])
            tdew_per = float(self.Tdew_per[k])
            tdew_mem = float(self.Tdew_mem[k])
        else:
            h_ret = h_perm = h_memb = t_ret = t_per = q_cond = 0.0
            tdew_ret = tdew_per = tdew_mem = 0.0

        row += [h_ret, h_perm, h_memb, t_ret, t_per, q_cond, tdew_ret, tdew_per, tdew_mem]

        return row

    # ==========================================
    # UNIFIED EXCEL EXPORT (Single result)
    # ==========================================

    def export_results_to_excel(
        self,
        filename: str = "HFM_Results.xlsx",
        case_name: str = "Default_Case",
        append: bool = False,  # False (default): overwrite the file; True: add to it
        elapsed_time: any = ""
    ) -> None:
        """
        Exports simulation results to a single Excel worksheet.

        Parameters
        ----------
        append : bool
            If False (default), overwrites the file if it exists.
            If True, appends rows to the existing file (used for batch/validator runs).
        """
        n_comp = len(self.components)
        N = self.NCells
        has_energy = self.T_ret is not None and len(self.T_ret) > 0

        case_str = str(case_name)
        disc_str = N
        comp_str = ", ".join(self.components)

        time_str = f"{elapsed_time:.2f}" if isinstance(elapsed_time, (int, float)) else elapsed_time

        file_exists = os.path.isfile(filename)

        # Overwrite or append
        if append and file_exists:
            wb = load_workbook(filename)
            ws = wb.active
            write_header = False
        else:
            # append=False: a new Workbook; wb.save() below overwrites the existing file.
            wb = Workbook()
            ws = wb.active
            ws.title = "HFM_Results"
            write_header = True

        if write_header:
            ws.append(self._build_header(n_comp))

        for k in range(N + 1):
            row = self._build_row(k, n_comp, N, case_str, disc_str, comp_str, has_energy, time_str)
            ws.append(row)

        wb.save(filename)
        action = "Appended to" if (append and file_exists) else "Overwritten/Created"
        print(f"[OK] {action}: {filename}  (Case: {case_name}, Nodes: {N+1})")

    # ==========================================
    # BATCH EXPORT (Multiple results at once)
    # export_batch (several simulations in one Excel file) was removed on 28-Nov-2026 (review of 24-Nov, item 14): no
    # caller in the private repository, the official one or OptiProcess. export_results_to_excel stays: the OptiProcess
    # HFM_Builder, the official Main_Simulation and the help example use it.
