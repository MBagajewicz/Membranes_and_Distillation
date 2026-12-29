#region Title: MassBalanceWithFugacityHFM
# Nature: Residual of the mass balance with fugacity driving force (frozen within an outer pass), its jacobian,
#         the direct cumulative-sum solve and the implicit march, for HFM
# Methodology: Prepare scaled residual and jacobian to be used in MassBalanceSolverHFM Class 
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#  0.0       13-May-2025    Diego Gabriel Oliva            Commented
#  0.1       07-Jun-2026    Qwen3.7 and Diego Oliva        Fixed scaling consistency (1e-12) between residual and jacobian
##################################################################################################################
#endregion

import numpy as np
from ..Simulation_Deadline import check as _deadline_check
from ..segunda_ordem import q_volume, q_volumes
from scipy.sparse import lil_matrix

# One implicit march since 04-Oct-2026 (code review C4), in the partial-pressure module.
from .Mass_Balance_Without_Pressure_Drop_HFM import marcha_implicita

# 25-Nov-2026 (SS3dy; item 5 of the review of 24-Nov): the linear operator A and the cache of its LU factorization
# (`_build_linear_operator`, `_LU_CACHE`) were removed. With the frozen flux, A reordered is bidiagonal and the
# solution is a cumulative sum: here since 12-Nov (SS3dp, `solve_linear_fast`); in the cold partial-pressure guess
# (`solve_partial_pressure_fast`, in the other module) since 25-Nov.


class MassBalanceWithFugacityHFM:
    """
    Mass balance without pressure drop of the hollow fiber module.
    """

    def __init__(self, geometry, properties, R, T, Permeance, n_comp, FFeed, PFeed, PPerm,
                 FugacityRetentate, FugacityPermeate,
                 ZRet=None, ZPerm=None, PRetCell=None, PPermCell=None):
        """Mass balance with fugacity driving force, at frozen fugacities for one outer pass.

        FugacityRetentate, FugacityPermeate (NCells+1, nc) [Pa]: the frozen fugacities (mean-state values at the volume
        positions in second order); ZRet, ZPerm, PRetCell, PPermCell: the compositions and pressures they were evaluated at."""
        self.geom = geometry
        self.props = properties
        self.R = R
        self.T = T
        self.Permeance = Permeance
        self.nc = n_comp
        self.FFeed = FFeed
        self.PFeed = PFeed
        self.PPerm = PPerm
        self.FugacityRetentate = FugacityRetentate
        self.FugacityPermeate = FugacityPermeate
        # Compositions and pressures that were used to evaluate the fugacities
        # above. They are optional (the linear fast path and the residuals do not
        # need them), but when supplied they let solve_marching_fast recover the
        # fugacity COEFFICIENTS phi = f / (x * P) and thus update the retentate
        # composition implicitly instead of freezing the whole fugacity.
        self.ZRet = ZRet
        self.ZPerm = ZPerm
        self.PRetCell = PRetCell
        self.PPermCell = PPermCell
        # When True, MassBalanceSolverHFM uses solve_marching_fast instead of the
        # (cheaper) frozen-fugacity direct solve (rung "cumulative_sum", "LU" until 03-Dec-2026; a cumulative sum since
        # SS3dp). The runner sets this only after the outer fugacity loop has failed
        # to converge, so normal candidates keep the fast path with no overhead.
        self.prefer_marching = False
        self.eps = 1e-8
        self.scale_comp = np.maximum(self.FFeed, self.eps)
        # Axial scheme (Second-Order branch, 26-Oct-2026; see segunda_ordem.py). In second order the simulator passes in
        # FugacityRetentate[k] and FugacityPermeate[k-1] the fugacities of the MEAN state of volume k, and the linear
        # solve, the residuals and least squares stay as they are. The march needs the nodal phi (`phi_nos`), because
        # it solves the mean composition of the volume implicitly.
        self.segunda_ordem = False
        self.phi_nos = None
        self.media_P = "integral"
        self.corte_rigidez = None
        self.ytip_ultimo = False   # COMPOSICAO_PONTA = 'ytip_ultimo', read by the march (SS3fa)
        self.meio_volume = False   # COMPOSICAO_PONTA = 'meio_volume', read by the march (SS3fj)

    # residuals, build_jac_sparsity and jacobian: with frozen fugacity they write the linear system of solve_linear_fast
    # as a scaled residual with a constant Jacobian (scaled identities, no derivative of phi). The solver ladder never
    # calls them with fugacity (two rungs since SS3ef); tools/revisao_codigo_24nov/ramos_28nov/ramos.py forces the
    # least-squares rung on S0 and S5 and uses them. Kept by the author's decision of 03-Dec-2026 (SS3eq).
    def residuals(self, x):
        """Scaled residual R(x), length 2 nc (NCells+1); linear in x.

        Same rows as the partial-pressure balance, with J_k = Q A_k (f_R[k] - f_P[k-1]) from the frozen fugacities, so J does
        not depend on x and R(x) = (A x - b) / scale_comp. Also stores last_FMemb, last_FugacityRet and last_FugacityPerm."""
        # least_squares has no callback; the budget is enforced here,
        # which every trust-region step must pass through.
        _deadline_check()

        NCells = self.geom.NCells
        nc = self.nc
        AREA = self.geom.AREA_SEG
        width = 2 * nc

        X = x.reshape((NCells + 1, width))
        FRet_Comp = X[:, :nc]
        FPerm_Comp = X[:, nc:2 * nc]

        scale_comp = self.scale_comp

        nR = nc + nc + NCells * (2 * nc)
        Res_Vec = np.zeros(nR)
        FMemb_saved = np.zeros((NCells + 1, nc))

        i = 0

        # ===============================
        # Boundary conditions
        # ===============================
        Res_Vec[i:i+nc] = (FRet_Comp[0] - self.FFeed) / scale_comp
        i += nc

        Res_Vec[i:i+nc] = (FPerm_Comp[NCells]) / scale_comp
        i += nc

        FugacityRet_saved = np.zeros((NCells + 1, nc))

        FugacityPerm_saved = np.zeros((NCells + 1, nc))

        # ===============================
        # Axial discretization loop
        # ===============================
        for k in range(1, NCells + 1):
            km = k - 1

            # driving force
            FMemb = q_volume(self.Permeance, km) * AREA[km] * (self.FugacityRetentate[k] - self.FugacityPermeate[km])

            # Retentate mass balance
            Res_Vec[i:i+nc] = (FRet_Comp[k] - FRet_Comp[km] + FMemb) / scale_comp
            i += nc
            FMemb_saved[k, :] = FMemb
            FugacityRet_saved[k] = self.FugacityRetentate[k]
            FugacityPerm_saved[km] = self.FugacityPermeate[km]

            # Permeate mass balance
            if k < NCells:
                Res_Vec[i:i+nc] = (FPerm_Comp[km] - FPerm_Comp[k] - FMemb) / scale_comp
            else:
                Res_Vec[i:i+nc] = (FPerm_Comp[km] - FMemb) / scale_comp
            i += nc

        self.last_FMemb = FMemb_saved
        self.last_FugacityRet = FugacityRet_saved
        self.last_FugacityPerm = FugacityPerm_saved
        return Res_Vec

    def build_jac_sparsity(self):
        """Sparsity pattern of the Jacobian (scaled identities, see `jacobian`)."""
        NCells = self.geom.NCells
        nc = self.nc
        width = 2 * nc
        nvar = (NCells + 1) * width
        neq = nc + nc + NCells * (2 * nc)
        
        Spa_Mat = lil_matrix((neq, nvar), dtype=int)
        row = 0
        
        # BC 1: Feed (depends only on FRet[0])
        for j in range(nc):
            Spa_Mat[row, j] = 1
            row += 1
        
        # BC 2: Permeate end (depends only on FPerm[NCells])
        baseN = NCells * width
        for j in range(nc):
            Spa_Mat[row, baseN + nc + j] = 1
            row += 1
        
        # Interior
        for k in range(1, NCells + 1):
            km = k - 1
            base_k = k * width
            base_km = km * width
            
            # Retentate balance equation: it does not depend on FPerm[km], because FMemb is constant in x
            Spa_Mat[row, base_k:base_k + nc] = 1      # dRes/dFRet[k]
            Spa_Mat[row, base_km:base_km + nc] = 1    # dRes/dFRet[km]
            row += 1
        
            # Permeate balance equation: it does not depend on FRet[k], because FMemb is constant in x
            Spa_Mat[row, base_km + nc:base_km + 2*nc] = 1  # dRes/dFPerm[km]
            if k < NCells:
                Spa_Mat[row, base_k + nc:base_k + 2*nc] = 1  # dRes/dFPerm[k]
            row += 1
            
        return Spa_Mat.tocsr()

    def jacobian(self, x):
        """Jacobian of `residuals`: constant, scaled identities, because the frozen flux does not depend on x."""
        NCells = self.geom.NCells
        nc = self.nc
        width = 2 * nc

        # FRet_Comp and FPerm_Comp only enter the derivatives of the identities; compositions are not computed here
        # because the fugacity is frozen (given from outside).
        
        scale_comp = self.scale_comp
        neq = nc + nc + NCells * (2 * nc)
        nvar = (NCells + 1) * width
        
        J = lil_matrix((neq, nvar), dtype=float)
        I_nc = np.eye(nc)
        row = 0

        # ===============================
        # Boundary conditions
        # ===============================
        # BC 1: Feed
        for j in range(nc):
            J[row + j, j] = 1.0 / scale_comp[j]
        row += nc
        
        # BC 2: Permeate end
        baseN = NCells * width
        for j in range(nc):
            J[row + j, baseN + nc + j] = 1.0 / scale_comp[j]
        row += nc

        # ===============================
        # Axial discretization loop
        # ===============================
        for k in range(1, NCells + 1):
            km = k - 1
            base_k = k * width
            base_km = km * width

            # The derivatives of FMemb are ZERO (frozen fugacity): the Jacobian is scaled identities.

            # Retentate mass balance
            rows = slice(row, row + nc)
            J[rows, base_k:base_k + nc] = I_nc / scale_comp[:, None]       # dRes/dFRet[k]
            J[rows, base_km:base_km + nc] = -I_nc / scale_comp[:, None]    # dRes/dFRet[km]
            # dRes/dFPerm[km] is 0
            row += nc

            # Permeate mass balance
            rows = slice(row, row + nc)
            # dRes/dFRet[k] is 0
            J[rows, base_km + nc:base_km + 2*nc] = I_nc / scale_comp[:, None]  # dRes/dFPerm[km]
            
            if k < NCells:
                J[rows, base_k + nc:base_k + 2*nc] = -I_nc / scale_comp[:, None] # dRes/dFPerm[k]
            row += nc

        return J.tocsr()
    
    def initial_guess(self,F_guess_from_other_result,G_guess_from_other_result):
        """Flatten the guess profiles (NCells+1, nc) of retentate and permeate into x, with the feed at node 0."""
        # ------------------------------------------------
        # Initial guess
        # ------------------------------------------------
        NCells = self.geom.NCells
        n_comp = self.nc

        F_guess = np.abs(F_guess_from_other_result)
        G_guess = np.abs(G_guess_from_other_result)

        width = 2 * n_comp
        x0 = np.zeros((NCells + 1) * width)
        for i in range(NCells + 1):
            idx = i * width
            x0[idx:idx+n_comp] = F_guess[i]           # FRet
            x0[idx+n_comp:idx+2*n_comp] = G_guess[i]      # FPerm 

        return x0


    # ------------------------------------------------------------------
    # FAST PATH: direct linear solve (FMemb is frozen -> system is linear)
    # ------------------------------------------------------------------
    def solve_linear_fast(self):
        """Solve the (linear) fugacity mass balance directly, by a cumulative
        sum of the frozen membrane flux, instead of nonlinear least squares.

        Returns
        -------
        x : ndarray              flat solution vector
        FRet_results : ndarray   (NCells+1, nc)
        FPerm_results : ndarray  (NCells+1, nc)
        """
        NCells = self.geom.NCells
        nc = self.nc
        width = 2 * nc
        AREA = self.geom.AREA_SEG

        # Frozen membrane molar flow per segment (k = 1..NCells), per component
        # FMemb[k] = Q * (w*dz) * (f_R,k - f_P,k-1)
        FMemb = (q_volumes(self.Permeance) * AREA[:, None]
                 * (self.FugacityRetentate[1:NCells + 1]
                    - self.FugacityPermeate[0:NCells]))  # shape (NCells, nc)

        # 12-Nov-2026 (SS3dp): with the frozen flux, the balances F_R[k] = F_R[k-1] - FMemb[k] and
        # F_P[k-1] = F_P[k] + FMemb[k], with F_R[0] = F_feed and F_P[N] = 0, have a direct cumulative-sum solution:
        #   F_R[k] = F_feed - sum_{j<=k} FMemb[j],    F_P[k] = sum_{j>k} FMemb[j].
        # It is the solution of the linear system A x = b (A has only 0 and +-1) that used to come from an LU solve.
        sol_mat = np.zeros((NCells + 1, width))
        sol_mat[0, :nc] = self.FFeed
        sol_mat[1:, :nc] = self.FFeed - np.cumsum(FMemb, axis=0)
        sol_mat[:NCells, nc:] = np.cumsum(FMemb[::-1], axis=0)[::-1]
        x = sol_mat.ravel()                      # view: x, FRet_results and FPerm_results share memory, as before
        FRet_results = sol_mat[:, :nc]
        FPerm_results = sol_mat[:, nc:2 * nc]

        # Recover diagnostics consumed downstream by the runner
        FMemb_saved = np.zeros((NCells + 1, nc))
        FMemb_saved[1:NCells + 1, :] = FMemb
        self.last_FMemb = FMemb_saved
        self.last_FugacityRet = self.FugacityRetentate
        self.last_FugacityPerm = self.FugacityPermeate

        return x, FRet_results, FPerm_results

    # ------------------------------------------------------------------
    # Marching fast path (robust for extreme permeance / oversized modules)
    # ------------------------------------------------------------------
    def _fugacity_coefficients(self):
        """Recover the fugacity COEFFICIENTS phi = f / (x * P) from the frozen
        fugacity arrays and the compositions/pressures they were evaluated at.

        Rationale: the fugacity f = phi * x * P mixes a STRONGLY composition-
        dependent factor (x, which the march must resolve implicitly) with a
        WEAKLY composition-dependent one (phi, safe to freeze across an outer
        iteration). Freezing f wholesale -- as solve_linear_fast does -- freezes
        x too, which is exactly what makes the outer loop diverge at extreme
        permeance. Freezing only phi keeps the nonideality while letting the
        march update x.

        Where a component is essentially absent (x -> 0) phi is ill-conditioned;
        we fall back to phi = 1 there, which is harmless because that component
        carries no flow.

        Returns (phi_ret, phi_perm) with shapes (NCells+1, nc), or None if the
        compositions/pressures were not supplied to the constructor.
        """
        if (self.ZRet is None or self.ZPerm is None
                or self.PRetCell is None or self.PPermCell is None):
            return None
        ZR = np.asarray(self.ZRet, dtype=float)
        ZP = np.asarray(self.ZPerm, dtype=float)
        PR = np.asarray(self.PRetCell, dtype=float)
        PP = np.asarray(self.PPermCell, dtype=float)
        fR = np.asarray(self.FugacityRetentate, dtype=float)
        fP = np.asarray(self.FugacityPermeate, dtype=float)

        x_floor = 1e-12
        denR = ZR * PR[:, None]
        denP = ZP * PP[:, None]
        phiR = np.where(ZR > x_floor, fR / np.maximum(denR, 1e-300), 1.0)
        phiP = np.where(ZP > x_floor, fP / np.maximum(denP, 1e-300), 1.0)
        # Guard against non-physical values from a bad outer guess.
        phiR = np.clip(np.nan_to_num(phiR, nan=1.0, posinf=1.0, neginf=1.0), 1e-6, 10.0)
        phiP = np.clip(np.nan_to_num(phiP, nan=1.0, posinf=1.0, neginf=1.0), 1e-6, 10.0)
        return phiR, phiP

    def solve_marching_fast(self, x0=None, tol=None, it_phase1=120, it_phase2=400,
                            res_accept=None):
        """Implicit forward march with the fugacity driving force (phi frozen,
        weak coupling); the body is `marcha_implicita`, shared with the
        partial-pressure model (see its docstring).

        Raises RuntimeError if the active-zone residual is not met, or if the
        fugacity coefficients are unavailable (constructor called without
        ZRet/ZPerm/PRetCell/PPermCell), so the caller falls back to
        solve_linear_fast / least squares.
        """
        # Acceptance of the march: the simulator's iteration_tolerance (30-Nov-2026, Fase 3 of the general review,
        # SS3el); until then a fixed 1e-6, looser than the default tolerance of 1e-8. 1e-6 stays for standalone use.
        if res_accept is None:
            res_accept = getattr(self, "march_res_accept", 1e-6)
        if self.segunda_ordem:
            return self._solve_marching_segunda_ordem(tol, it_phase1, it_phase2, res_accept)
        phis = self._fugacity_coefficients()
        if phis is None:
            raise RuntimeError(
                "marching fast path needs ZRet/ZPerm/PRetCell/PPermCell to recover phi")
        phiR, phiP = phis

        # Tolerance on |G - u| of the march's Newton outer loop (SS3eo) -- a COMPOSITION residual
        # (dimensionless), from `march_tol`. The 1e-6 fallback is for standalone
        # use, with no simulator to supply a tolerance.
        if tol is None:
            tol = getattr(self, "march_tol", None)
            if tol is None:
                tol = 1e-6

        PR = np.asarray(self.PRetCell, dtype=float)
        PP = np.asarray(self.PPermCell, dtype=float)
        x, FR, FP, xR, xPc = marcha_implicita(
            self, np.asarray(self.FFeed, dtype=float), self.Permeance,
            np.asarray(self.geom.AREA_SEG, dtype=float), PR, PP,
            self.geom.NCells, self.nc, tol, it_phase1, it_phase2, res_accept,
            phiR=phiR, phiP=phiP)
        # Fugacities consistent with the converged march (consumed downstream).
        self.last_FugacityRet = phiR * PR[:, None] * xR
        self.last_FugacityPerm = phiP * PP[:, None] * xPc
        return x, FR, FP

    def _solve_marching_segunda_ordem(self, tol, it_phase1, it_phase2, res_accept):
        """Marcha de segunda ordem (ponto medio por volume, phi congelado por no). Ver `marcha_implicita`."""
        from ..segunda_ordem import coeficientes_medios
        if self.phi_nos is None or self.PRetCell is None or self.PPermCell is None:
            raise RuntimeError("marcha de segunda ordem precisa de phi_nos, PRetCell e PPermCell")
        if self.corte_rigidez is not None:
            raise RuntimeError("marcha de segunda ordem sem volumes rigidos: use corte_rigidez = None")
        if tol is None:
            tol = getattr(self, "march_tol", None)
            if tol is None:
                tol = 1e-6
        phiR, phiP = (np.asarray(a, dtype=float) for a in self.phi_nos)
        PR = np.asarray(self.PRetCell, dtype=float)
        PP = np.asarray(self.PPermCell, dtype=float)
        cR, cP = coeficientes_medios(PR, PP, phiR, phiP, modo_P=self.media_P)
        x, FR, FP, xR, xPc = marcha_implicita(
            self, np.asarray(self.FFeed, dtype=float), self.Permeance,
            np.asarray(self.geom.AREA_SEG, dtype=float), PR, PP,
            self.geom.NCells, self.nc, tol, it_phase1, it_phase2, res_accept, cR=cR, cP=cP)
        # nodal fugacities of the converged state (report); the gate uses the mean state
        self.last_FugacityRet = phiR * PR[:, None] * xR
        self.last_FugacityPerm = phiP * PP[:, None] * xPc
        return x, FR, FP
