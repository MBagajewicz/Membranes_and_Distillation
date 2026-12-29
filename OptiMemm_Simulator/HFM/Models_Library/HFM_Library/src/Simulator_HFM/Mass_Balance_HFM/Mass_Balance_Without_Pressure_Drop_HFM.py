#region Title: MassBalanceWithoutPressureDropHFM
# Nature: Residual of mass balance without pressure drop equation plus jacobian for HFM
# Methodology: Prepare scaled residual and jacobian to be used in MassBalanceSolverHFM Class 
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#  0.0       13-May-2025    Diego Gabriel Oliva            Commented
#  0.1       07-Jun-2026    Qwen3.7 and Diego Oliva        Fixed scaling consistency (1e-12) between residual and jacobian
#  0.2       Jul-2026       João Tupinambá                 Marching solver: both phases had a fixed iteration count
#                                                          and no convergence test, so they kept running after
#                                                          converging. Each phase now exits when converged or
#                                                          provably stalled.
#  0.3       01-Dec-2026    João Tupinambá                 Marching solver: Newton on the permeate composition with
#                                                          the analytic Jacobian replaces the damped fixed point and
#                                                          the dead-zone index (SIMULATOR_CHANGELOG SS3eo, D20).
##################################################################################################################
#endregion

import numpy as np
from ..Simulation_Deadline import check as _deadline_check
from ..failures import RungNotConverged
from ..second_order import q_volume, q_volumes
from scipy.sparse import lil_matrix
from scipy.optimize import brentq

# --- inner damping schedule (solve_partial_pressure_fast) -------------------
# Length of the unbroken run of improving sweeps required before the damping
# ceiling is allowed to rise again. See the discussion in
# solve_partial_pressure_fast. Set to a huge value to recover the one-way
# ratchet (only useful for reproducing the pre-fix behaviour).
_DAMP_CEILING_RECOVERY_RUN = 50
# The A/B switch _DAMP_RATCHET (False = the original schedule, x1.1 up to a fixed
# 0.7 and x0.5 down to 0.05) was removed on 28-Nov-2026 (review of 24-Nov, item 10;
# the ratchet has been the only schedule in use). The old branch is in git history.

# ------------------------------------------------------------------
# Marching solver (`implicit_march`): outer loop by Newton (01-Dec-2026, SS3eo, decision D20).
#
# Until 30-Nov-2026 the outer loop on the permeate composition was a damped fixed point in two phases with a dead-zone
# index (kstag: the first node with total permeate <= 0). Two defects, measured
# (tools/revisao_codigo_24nov/marcha_newton_01dez/):
#   * the fixed point converges only if the eigenvalues of dG/du stay inside the damping circle. In a ternary with
#     pressure ratio 1.6 one eigenvalue has real part 1.05, so no damping converges (1 of 24 cases solved); in a
#     narrow-bore S5 candidate phase 1 did not contract either (SS3x);
#   * in the upwind model every solution with a defined permeate composition has F_P > 0 before the tip (isolate
#     F_P[k-1] in the permeate balance: the right-hand side is positive), so kstag fired only on non-converged iterates,
#     and once it turned a whole module into a false fixed point with nothing permeating.
# Newton with the analytic Jacobian (propagated along the march, checked against finite differences to 1.5e-5) solves
# 22 of those 24 cases, all 150 real initial guesses measured, in 3 iterations, 2 to 3 times faster per call.
_MARCH_NEWTON_MAXIT = 30          # Newton iterations of the outer loop
_MARCH_NEWTON_MIN_STEP = 1e-6     # smallest line-search step before the march gives up


def implicit_permeation_cell(F, qa, pr, c):
    """Implicit local permeation step for ONE cell (shared by the partial-pressure
    and fugacity marching solvers).

    Solves, for the cell's membrane transfer M (per component):

        M_i = qa_i * ( pr_i * (F_i - M_i)/S  -  c_i ),    S = sum_j (F_j - M_j)

    where the flux is written at the DOWNSTREAM retentate composition
    x_R,i = (F_i - M_i)/S, exactly as in `residuals`. F is the retentate entering
    the cell.

    Parameters
    ----------
    F  : (nc,) retentate molar flow entering the cell [mol/s]
    qa : (nc,) permeance * segment area, Q_i * A_k
    pr : scalar OR (nc,) retentate-side driving coefficient.
         - partial-pressure model : pr = P_R,k            (scalar, phi = 1)
         - fugacity model         : pr_i = phi_R,k,i * P_R,k   (per component)
    c  : (nc,) frozen permeate-side term.
         - partial-pressure model : c_i = P_P,k-1 * x_P,k-1,i
         - fugacity model         : c_i = phi_P,k-1,i * P_P,k-1 * x_P,k-1,i
         (i.e. c is simply the permeate-side fugacity/partial pressure.)

    Given S, each component has the closed form

        M_i(S) = qa_i * (pr_i*F_i - c_i*S) / (S + qa_i*pr_i)

    and S solves the scalar equation  S + sum_i M_i(S) = sum_i F_i, found
    robustly by bracketing + brentq. Solving the cell implicitly is what makes
    the march unconditionally stable: the large gain Q*A*P_R is absorbed inside
    the cell instead of being propagated by the outer iteration.

    Structural properties (no projections, no sign constraints):
      - M_i < F_i strictly  -> the downstream retentate stays positive;
      - M_i may be negative -> counter-permeation is allowed naturally.
    """
    SF = F.sum()
    if SF < 1e-30:
        return np.zeros_like(F)

    # NOTE: a safeguarded Newton with the closed-form derivative
    #   g'(S) = -1 + sum_i qa_i*pr_i*(F_i + qa_i*c_i) / (S + qa_i*pr_i)^2
    # was tried here on the assumption that brentq needs ~50 evaluations per
    # cell. It does not -- Brent's method is superlinear and converges in far
    # fewer, and Newton costs two Python/NumPy callbacks per iteration instead of
    # one. Measured consistently SLOWER (5.5 s -> 7.9 s on a marching-dominated
    # candidate). Do not re-add it without measuring.
    def g(S):
        """Cell closure g(S) = SF - S - sum_i M_i(S); its root is the outgoing retentate flow."""
        return SF - S - (qa * (pr * F - c * S) / (S + qa * pr)).sum()

    lo, hi = max(1e-14 * SF, 1e-290), SF
    glo, ghi = g(lo), g(hi)
    if glo > 0 and ghi <= 0:
        S = brentq(g, lo, hi, xtol=1e-300, rtol=8.9e-16)
    elif glo <= 0 and ghi <= 0:
        Ss = np.geomspace(lo, hi, 80)
        gs = [g(S) for S in Ss]
        idx = [i for i in range(len(Ss) - 1) if gs[i] * gs[i + 1] < 0]
        S = brentq(g, Ss[idx[0]], Ss[idx[0] + 1], xtol=1e-300, rtol=8.9e-16) if idx else lo
    else:
        # g(SF) > 0: NET counter-flow in the cell (the permeate returns more than it receives), and the retentate
        # leaving is LARGER than the one entering, S > SF. Until 04-Oct-2026 S = SF was returned here, which does not
        # close the cell balance. For S > SF the solution stays physical (F_i - M_i = S (F_i + qa_i c_i)/(S + qa_i pr_i)
        # > 0) and g -> -inf as S grows, so the bracket widens upward until the sign changes. Code review B7:
        # unreachable in the scenarios (P_P << P_R), fixed for consistency with the signed balance.
        hi2 = 2.0 * hi
        while g(hi2) > 0.0 and hi2 < 1e6 * hi:
            hi2 *= 2.0
        S = brentq(g, hi, hi2, xtol=1e-300, rtol=8.9e-16) if g(hi2) <= 0.0 else hi
    return qa * (pr * F - c * S) / (S + qa * pr)


def _cell_and_derivatives(F, qa, pr, c):
    """Implicit cell (`implicit_permeation_cell`) and its derivatives dM/dF and dM/dc, (nc, nc) each.

    With S the outgoing retentate flow, the closed form M_i(S) = qa_i (pr_i F_i - c_i S)/(S + qa_i pr_i) gives the partial
    derivatives at fixed S, and the cell equation g(S) = sum F - S - sum M(S) = 0 gives dS/dF and dS/dc by the implicit
    function theorem. Total derivative: dM/dz = dM/dz|_S + (dM/dS) (dS/dz)^T. SS3eo."""
    M = implicit_permeation_cell(F, qa, pr, c)
    pr = np.broadcast_to(np.asarray(pr, dtype=float), F.shape)
    S = float(np.sum(F - M))
    den = S + qa * pr
    dMdS = -qa * pr * (F + qa * c) / den ** 2
    D = 1.0 + dMdS.sum()
    dSdc = (qa * S / den) / D
    dSdF = (1.0 - qa * pr / den) / D
    dMdc = np.diag(-qa * S / den) + np.outer(dMdS, dSdc)
    dMdF = np.diag(qa * pr / den) + np.outer(dMdS, dSdF)
    return M, dMdF, dMdc


def implicit_march(owner, FFeed, Q, AREA, PR, PP, NCells, nc, tol, it_phase1, it_phase2, res_accept,
                     phiR=None, phiP=None, cR=None, cP=None):
    """Countercurrent solve: implicit forward march, volume by volume, with Newton on the permeate composition.

    Shared by the partial-pressure model (phiR = phiP = None) and the fugacity model (phi frozen). For a permeate
    composition u = y_P at nodes 0..N-1, `G(u)` marches from the feed to the tip: volume k+1 takes the retentate F leaving
    volume k and solves its flux implicitly (`implicit_permeation_cell`), which keeps the retentate positive and absorbs
    the large gain Q A P_R inside the cell; the permeate is the cumulative sum of the fluxes from the tip, and G(u) is its
    composition. The outer loop solves H(u) = G(u) - u = 0 by Newton with the analytic Jacobian dG/du, propagated along
    the same march (`_cell_and_derivatives`), a dense LU of size N*nc, and a backtracking line search that also requires a
    positive permeate at every node. The Newton step keeps sum_i u_k,i = 1, because sum_i G_k,i = 1.

    Driving force of volume k+1 (cell index k): partial pressures pr = P_R[k+1], c = P_P[k] u[k]; fugacity
    pr_i = phi_R[k+1],i P_R[k+1], c_i = phi_P[k],i P_P[k] u[k],i; second order (cR, cP: mean-state coefficients) the
    midpoint, M = 2 * cell(F, Q A/2, cR[k], cP[k] u[k]), with u the MEAN permeate composition of the volume.

    tol: Newton stops on max|H| < tol (march_tol, a composition). it_phase1 and it_phase2 are kept in the signature for
    the callers and are not used (the two-phase fixed point was replaced on 01-Dec-2026, SS3eo). The result is accepted
    only if the flux residual of the reconstructed flows is below res_accept; otherwise RuntimeError, and the caller goes
    on (least squares, or the next rung). Writes `owner.last_march_exit` and `owner.last_FMemb`. Returns (x, FR, FP, xR, xPc).
    """
    fug = phiR is not None
    mean = cR is not None
    # TIP_COMPOSITION = 'ytip_last' (17-Dec-2026, SS3fa): G of the last volume is (y[N-1] + y_tip)/2, with y_tip of the
    # retentate leaving the march (node N) and the nodal phi of the pass; dG/du gets dy_tip/dF_R[N] dF_R[N]/du
    ytip = mean and bool(getattr(owner, "ytip_last", False))
    # TIP_COMPOSITION = 'half_volume' (21-Dec-2026, SS3fj): G of every volume is (y[k] + y[k+1])/2, the compositions of
    # its two nodes, with y[N] = y_tip; without y_tip, the mean of the flows (as mean_compositions)
    half = ytip and bool(getattr(owner, "half_volume", False))
    if ytip:
        from ..second_order import ytip_from_retentate, q_tip
        _phn = getattr(owner, "phi_nodes", None)
        _phRN = None if _phn is None else np.asarray(_phn[0], dtype=float)[NCells]
        _phPN = None if _phn is None else np.asarray(_phn[1], dtype=float)[NCells]

        def _y_tip(FRN, derivative):
            return ytip_from_retentate(FRN, PR[NCells], PP[NCells], q_tip(Q), _phRN, _phPN, derivative=derivative)
    N = NCells
    n = N * nc
    eps = 1e-300

    def coefficients(k):
        """(flux factor, qa, pr, weight of u) of volume k+1."""
        if mean:
            return 2.0, 0.5 * q_volume(Q, k) * AREA[k], cR[k], cP[k]
        if fug:
            return 1.0, Q * AREA[k], phiR[k + 1] * PR[k + 1], phiP[k] * PP[k]
        return 1.0, Q * AREA[k], PR[k + 1], PP[k] * np.ones(nc)

    def march(U, with_derivative):
        """One march for the permeate composition U (N, nc): fluxes M, permeate FP, G(U), permeate sums and dG/du."""
        M = np.zeros((N, nc))
        F = FFeed.copy()
        dF = np.zeros((nc, n)) if with_derivative else None      # dF_R/du of the retentate entering the volume
        dM = np.zeros((N, nc, n)) if with_derivative else None
        for k in range(N):
            factor, qa, pr, w = coefficients(k)
            c = w * U[k]
            if with_derivative:
                m, dMdF, dMdc = _cell_and_derivatives(F, qa, pr, c)
                d = dMdF @ dF
                d[:, k * nc:(k + 1) * nc] += dMdc * w[None, :]
                dM[k] = factor * d
                dF = dF - dM[k]
            else:
                m = implicit_permeation_cell(F, qa, pr, c)
            M[k] = factor * m
            F = F - M[k]
        FP = np.zeros((N + 1, nc))
        FP[:N] = np.cumsum(M[::-1], axis=0)[::-1]
        mP = FP[:N] + FP[1:N + 1] if mean else FP[:N]
        s = mP.sum(axis=1)
        G = mP / np.where(s > 0, s, 1.0)[:, None]
        yN = dyt = None
        yt = None
        if ytip and s[N - 1] > 0:
            yt, dyt = _y_tip(F, with_derivative)
            if yt is not None and not half:
                yN = G[N - 1].copy()
                g = 0.5 * (yN + yt)
                G[N - 1] = g / g.sum()
        nodal = half and yt is not None
        if nodal:
            sn = FP[:N].sum(axis=1)
            if np.any(sn <= 0.0):
                nodal = False
            else:
                yn = np.vstack([FP[:N] / sn[:, None], np.asarray(yt, dtype=float)[None, :]])
                G = 0.5 * (yn[:-1] + yn[1:])
                G = G / G.sum(axis=1)[:, None]
        J = None
        if with_derivative:
            dFP = np.zeros((N + 1, nc, n))
            dFP[:N] = np.cumsum(dM[::-1], axis=0)[::-1]
            if nodal:
                # dy[j]/du = (I - y[j] 1^T) dFP[j] / sum FP[j]; dy[N]/du = dy_tip/dF_R[N] dF_R[N]/du
                dy = [((np.eye(nc) - np.outer(yn[j], np.ones(nc))) @ dFP[j]) / sn[j] for j in range(N)]
                dy.append(dyt @ dF)
                J = np.zeros((n, n))
                for k in range(N):
                    J[k * nc:(k + 1) * nc] = 0.5 * (dy[k] + dy[k + 1])
                return M, FP, G, s, J
            dm = dFP[:N] + dFP[1:N + 1] if mean else dFP[:N]
            J = np.zeros((n, n))
            for k in range(N):
                J[k * nc:(k + 1) * nc] = ((np.eye(nc) - np.outer(G[k], np.ones(nc))) @ dm[k]) / s[k]
            if yN is not None:
                k = N - 1
                J[k * nc:(k + 1) * nc] = (0.5 * ((np.eye(nc) - np.outer(yN, np.ones(nc))) @ dm[k]) / s[k]
                                          + 0.5 * (dyt @ dF))
        return M, FP, G, s, J

    U = np.tile(FFeed / max(FFeed.sum(), eps), (N, 1))
    hist = []
    output = "exhausted"
    for _ in range(_MARCH_NEWTON_MAXIT):
        _deadline_check()   # per-candidate wall-clock budget
        M, FP, G, s, J = march(U, True)
        if np.any(s <= 0.0):
            output = "nonpositive permeate"
            break
        H = (G - U).ravel()
        nr = float(np.max(np.abs(H)))
        hist.append(nr)
        if nr < tol:
            output = "converged"
            break
        try:
            du = np.linalg.solve(J - np.eye(n), -H)
        except np.linalg.LinAlgError:
            output = "singular"
            break
        a = 1.0
        while a >= _MARCH_NEWTON_MIN_STEP:
            Ut = U + a * du.reshape(N, nc)
            _, _, Gt, st, _ = march(Ut, False)
            if np.all(st > 0.0) and np.max(np.abs(Gt - Ut)) < (1.0 - 1e-4 * a) * nr:
                break
            a *= 0.5
        if a < _MARCH_NEWTON_MIN_STEP:
            output = "line search"
            break
        U = Ut
    owner.last_march_exit = {
        "method": "newton", "exit": output, "iters": len(hist),
        "residual": hist[-1] if hist else float("inf"), "tol": tol,
    }
    M, FP, _, _, _ = march(U, False)

    # Reconstruct the flows and check the flux residual on all cells.
    FR = np.empty((N + 1, nc))
    FR[0] = FFeed
    FR[1:] = FFeed - np.cumsum(M, axis=0)
    FRp = np.maximum(FR, 0.0)
    FPp = np.maximum(FP, 0.0)
    xR = FRp / np.maximum(FRp.sum(1), eps)[:, None]
    xPc = FPp / np.maximum(FPp.sum(1), eps)[:, None]
    if mean:
        from ..second_order import mean_compositions
        _yt = _y_tip(FR[N], False)[0] if ytip else None
        _xRm, _yPm, _sR, _sP = mean_compositions(FR, FP, _yt, nodal=half)
        Mm = q_volumes(Q) * AREA[:, None] * (cR * _xRm - cP * _yPm)
    elif fug:
        Mm = Q * AREA[:, None] * (
            phiR[1:N + 1] * PR[1:N + 1, None] * xR[1:N + 1]
            - phiP[0:N] * PP[0:N, None] * xPc[0:N])
    else:
        Mm = Q * AREA[:, None] * (
            PR[1:N + 1, None] * xR[1:N + 1]
            - PP[0:N, None] * xPc[0:N])
    res_act = float(np.max(np.abs(M - Mm)) / max(FFeed.max(), 1e-30))
    if output != "converged" or not np.isfinite(res_act) or res_act > res_accept:
        label = "marching fast path (fugacity)" if fug else "marching fast path"
        # RungNotConverged (a RuntimeError) since 03-Dec-2026, task 16: the solver catches only this failure of the march.
        raise RungNotConverged(f"{label} [{output}] residual {res_act:.2e} above acceptance {res_accept:.0e}")

    sol = np.zeros((N + 1, 2 * nc))
    sol[:, :nc] = FR
    sol[:, nc:2 * nc] = FP
    x = sol.reshape(-1)
    FMemb_saved = np.zeros((N + 1, nc))
    FMemb_saved[1:N + 1, :] = M
    owner.last_FMemb = FMemb_saved
    return x, FR, FP, xR, xPc


class MassBalanceWithoutPressureDropHFM:
    """
    Mass balance without pressure drop of the hollow fiber module.
    """

    def __init__(self, geometry, properties, R, T, Permeance, n_comp, FFeed, PFeed, PPerm, PRetCell, PPermCell):
        """Mass balance with partial pressures, for one module at fixed pressure profiles.

        geometry: SimulatorGeometryHFM; T [K]; Permeance (nc,) [mol/(m2 s Pa)]; FFeed (nc,) [mol/s] per tube; PFeed, PPerm [Pa];
        PRetCell, PPermCell (NCells+1,) [Pa], the pressure profiles of the current outer pass."""
        self.geom = geometry
        self.props = properties
        self.R = R
        self.T = T
        self.Permeance = Permeance
        self.nc = n_comp
        self.FFeed = FFeed
        self.PFeed = PFeed
        self.PPerm = PPerm
        self.PRetCell = np.asarray(PRetCell)
        self.PPermCell = np.asarray(PPermCell)
        self.eps = 1e-12

        self.scale_comp = np.maximum(self.FFeed, self.eps)

        # Axial scheme (Second-Order branch, 26-Oct-2026; see second_order.py). The simulator sets it after building;
        # the default is the usual one.
        self.second_order = False
        self.mean_P_rule = "integral"
        self.stiffness_cutoff = None
        self.ytip_last = False   # TIP_COMPOSITION = 'ytip_last' (SS3fa); the simulator sets it
        self.half_volume = False   # TIP_COMPOSITION = 'half_volume' (SS3fj); the simulator sets it

    def _mean_driving_force(self, FR, FP):
        """(dR, dP) of the mean state per volume, (N, nc) each, in Pa, with the current pressures of the module."""
        from ..second_order import driving_force
        dR, dP, _stiff = driving_force(FR, FP, self.PRetCell, self.PPermCell, self.Permeance, self.geom.AREA_SEG,
                                    mode_P=self.mean_P_rule, stiffness_cutoff=self.stiffness_cutoff, ytip_last=self.ytip_last,
                                    half_volume=self.half_volume)
        return dR, dP

    def _mean_coefs(self):
        """Mean-state coefficients (cR, cP) of each volume for the march, from the current pressures."""
        from ..second_order import mean_coefficients
        return mean_coefficients(self.PRetCell, self.PPermCell, nc=self.nc, mode_P=self.mean_P_rule)


    def residuals(self, x):
        """Scaled residual R(x), length 2 nc (NCells+1).

        x: flat vector of (NCells+1, 2 nc), row k = [F_R,1..nc[k], F_P,1..nc[k]] [mol/s]. Rows: F_R[0] = F_feed; F_P[N] = 0;
        for k = 1..N, retentate F_R[k] - F_R[k-1] + J_k = 0 and permeate F_P[k-1] - F_P[k] - J_k = 0 (F_P[N] = 0 at k = N),
        with J_k = Q A_k (P_R[k] x_R[k] - P_P[k-1] y_P[k-1]) in upwind or the mean state of the volume in second order. Every
        row is divided by scale_comp = max(F_feed, eps). Also stores last_FMemb (NCells+1, nc)."""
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

        eps = self.eps
        scale_comp = self.scale_comp
        
        SumFRet_Comp = FRet_Comp.sum(axis=1)
        SumFPerm_Comp = FPerm_Comp.sum(axis=1)

        invSumFRet_Comp = 1.0 / np.maximum(SumFRet_Comp, eps)
        invSumFPerm_Comp = 1.0 / np.maximum(SumFPerm_Comp, eps)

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

        if self.second_order:
            _dR, _dP = self._mean_driving_force(FRet_Comp, FPerm_Comp)

        # ===============================
        # Axial discretization loop
        # ===============================
        for k in range(1, NCells + 1):
            km = k - 1

            if self.second_order:
                FMemb = q_volume(self.Permeance, km) * AREA[km] * (_dR[km] - _dP[km])
            else:
                ZRet_k = FRet_Comp[k] * invSumFRet_Comp[k]
                ZPerm_km = FPerm_Comp[km] * invSumFPerm_Comp[km]

                # driving force
                FMemb = self.Permeance * AREA[km] * (self.PRetCell[k] * ZRet_k - self.PPermCell[km] * ZPerm_km)

            # Retentate mass balance
            Res_Vec[i:i+nc] = (FRet_Comp[k] - FRet_Comp[km] + FMemb) / scale_comp
            i += nc
            FMemb_saved[k, :] = FMemb

            # Permeate mass balance
            if k < NCells:
                Res_Vec[i:i+nc] = (FPerm_Comp[km] - FPerm_Comp[k] - FMemb) / scale_comp
            else:
                Res_Vec[i:i+nc] = (FPerm_Comp[km] - FMemb) / scale_comp
            i += nc

        self.last_FMemb = FMemb_saved
        return Res_Vec

    def build_jac_sparsity(self):
        """Sparsity pattern of the Jacobian of `residuals` (each row depends on the nodes of its cell)."""
        NCells = self.geom.NCells
        nc = self.nc
        width = 2 * nc
        nvar = (NCells + 1) * width
        neq = nc + nc + NCells * (2 * nc)

        if self.second_order:
            # each equation of volume k depends on the flows at nodes k-1 and k, in both streams
            M = lil_matrix((neq, nvar), dtype=int)
            for j in range(nc):
                M[j, j] = 1
                M[nc + j, NCells * width + nc + j] = 1
            row = 2 * nc
            for k in range(1, NCells + 1):
                for _side in range(2):
                    for _ in range(nc):
                        M[row, (k - 1) * width:(k + 1) * width] = 1
                        row += 1
            return M.tocsr()

        Spa_Mat = lil_matrix((neq, nvar), dtype=int)
        row = 0
        
        # BC 1: Feed
        for j in range(nc):
            Spa_Mat[row, j] = 1
            row += 1
        
        # BC 2: Permeate end
        baseN = NCells * width
        for j in range(nc):
            Spa_Mat[row, baseN + nc + j] = 1
            row += 1
        
        # Interior
        for k in range(1, NCells + 1):
            km = k - 1
            base_k = k * width
            base_km = km * width
            
            for _ in range(nc):
                # Retentate balance dependencies
                Spa_Mat[row, base_k:base_k + nc] = 1
                Spa_Mat[row, base_km:base_km + nc] = 1
                Spa_Mat[row, base_km + nc:base_km + 2*nc] = 1
                row += 1
            
                # Permeate balance dependencies
                Spa_Mat[row, base_k:base_k + nc] = 1
                Spa_Mat[row, base_km + nc:base_km + 2*nc] = 1
                if k < NCells:
                    Spa_Mat[row, base_k + nc:base_k + 2*nc] = 1
                row += 1
            
        return Spa_Mat.tocsr()

    def _jacobian_second_order(self, x):
        """Analytic Jacobian of the second-order residual. dJ/dF of the two nodes of the volume: each node enters the mean
        flow with weight 1/2, and d(m/sum m)/dm = (I - x 1^T)/sum m. Stiff volumes (with `stiffness_cutoff`) keep the upwind
        Jacobian."""
        from ..second_order import mean_compositions, mean_coefficients, stiff_volumes
        NCells = self.geom.NCells
        nc = self.nc
        AREA = self.geom.AREA_SEG
        width = 2 * nc
        X = x.reshape((NCells + 1, width))
        FR = X[:, :nc]
        FP = X[:, nc:2 * nc]
        # with y_tip the last volume's permeate is (y[N-1] + y_tip(F_R[N]))/2: half the derivative of y[N-1] and a block in
        # F_R[N] (SS3fa)
        yt = dyt = None
        if self.ytip_last:
            from ..second_order import ytip_from_retentate, q_tip
            yt, dyt = ytip_from_retentate(FR[NCells], self.PRetCell[NCells], self.PPermCell[NCells],
                                        q_tip(self.Permeance),
                                        derivative=True)
        nodal = bool(getattr(self, "half_volume", False)) and yt is not None
        xR, yP, sR, sP = mean_compositions(FR, FP, yt, nodal=nodal)
        cR, cP = mean_coefficients(self.PRetCell, self.PPermCell, nc=nc, mode_P=self.mean_P_rule)
        sN = float(np.maximum(FP[NCells - 1], 0.0).sum())
        ytip_N = yt is not None and sN > 1e-300
        stiff = stiff_volumes(self.Permeance, AREA, cR, cP, sR, sP, self.stiffness_cutoff)
        sc = self.scale_comp
        neq = nc + nc + NCells * (2 * nc)
        nvar = (NCells + 1) * width
        J = lil_matrix((neq, nvar), dtype=float)
        I_nc = np.eye(nc)
        for j in range(nc):
            J[j, j] = 1.0 / sc[j]
            J[nc + j, NCells * width + nc + j] = 1.0 / sc[j]
        row = 2 * nc
        for k in range(1, NCells + 1):
            km = k - 1
            b_k = k * width
            b_km = km * width
            QA = q_volume(self.Permeance, km) * AREA[km]
            if stiff is not None and stiff[km]:
                sRk = max(FR[k].sum(), 1e-12)
                zR = FR[k] / sRk
                sPk = max(FP[km].sum(), 1e-12)
                zP = FP[km] / sPk
                dR_k = (QA[:, None] * self.PRetCell[k]) * (I_nc - zR[:, None]) / sRk
                dP_km = -(QA[:, None] * self.PPermCell[km]) * (I_nc - zP[:, None]) / sPk
                dRk, dRkm, dPk, dPkm = dR_k, 0.0 * I_nc, 0.0 * I_nc, dP_km
            elif nodal:
                # 'half_volume' (SS3fj): yP = (y[km] + y[k])/2, y[j] = F_P[j]/sum F_P[j], y[N] = y_tip(F_R[N])
                gR = (QA * cR[km])[:, None] * (I_nc - xR[km][:, None]) / max(sR[km], 1e-12)
                dRk = dRkm = 0.5 * gR
                Pkm = np.maximum(FP[km], 0.0)
                s_km = max(Pkm.sum(), 1e-12)
                dPkm = -(QA * cP[km])[:, None] * 0.5 * (I_nc - (Pkm / s_km)[:, None]) / s_km
                if k < NCells:
                    Pk = np.maximum(FP[k], 0.0)
                    s_k = max(Pk.sum(), 1e-12)
                    dPk = -(QA * cP[km])[:, None] * 0.5 * (I_nc - (Pk / s_k)[:, None]) / s_k
                else:
                    dPk = 0.0 * I_nc     # F_P[N] is fixed by the boundary condition
                    dRk = dRk - (QA * cP[km])[:, None] * (0.5 * dyt)
            else:
                gR = (QA * cR[km])[:, None] * (I_nc - xR[km][:, None]) / max(sR[km], 1e-12)
                gP = -(QA * cP[km])[:, None] * (I_nc - yP[km][:, None]) / max(sP[km], 1e-12)
                dRk = dRkm = 0.5 * gR
                dPk = dPkm = 0.5 * gP
                if k == NCells:
                    dPk = 0.0 * I_nc     # F_P[N] is fixed by the boundary condition; the mean sees it as 0
                    if ytip_N:
                        yN = np.maximum(FP[km], 0.0) / sN
                        dPkm = -(QA * cP[km])[:, None] * 0.5 * (I_nc - yN[:, None]) / max(sN, 1e-12)
                        dRk = dRk - (QA * cP[km])[:, None] * (0.5 * dyt)
            rows = slice(row, row + nc)
            J[rows, b_k:b_k + nc] = (I_nc + dRk) / sc[:, None]
            J[rows, b_km:b_km + nc] = (-I_nc + dRkm) / sc[:, None]
            J[rows, b_km + nc:b_km + 2 * nc] = dPkm / sc[:, None]
            if k < NCells:
                J[rows, b_k + nc:b_k + 2 * nc] = dPk / sc[:, None]
            row += nc
            rows = slice(row, row + nc)
            J[rows, b_k:b_k + nc] = (-dRk) / sc[:, None]
            J[rows, b_km:b_km + nc] = (-dRkm) / sc[:, None]
            J[rows, b_km + nc:b_km + 2 * nc] = (I_nc - dPkm) / sc[:, None]
            if k < NCells:
                J[rows, b_k + nc:b_k + 2 * nc] = (-I_nc - dPk) / sc[:, None]
            row += nc
        return J.tocsr()

    def jacobian(self, x):
        """Analytic Jacobian of `residuals` at x (sparse CSR), with the same row scaling."""
        if self.second_order:
            return self._jacobian_second_order(x)
        NCells = self.geom.NCells
        nc = self.nc
        AREA = self.geom.AREA_SEG
        width = 2 * nc
        eps = 1e-12

        X = x.reshape((NCells + 1, width))
        FRet_Comp = X[:, :nc]
        FPerm_Comp = X[:, nc:2*nc]

        # CAMBIO 2 y 3: Usar scale constante y las presiones del objeto
        scale_comp = self.scale_comp
        PRetCell = self.PRetCell
        PPermCell = self.PPermCell

        SumFRet_Comp = FRet_Comp.sum(axis=1)
        SumFPerm_Comp = FPerm_Comp.sum(axis=1)
        SumFRet_safe = np.maximum(SumFRet_Comp, eps)
        SumFPerm_safe = np.maximum(SumFPerm_Comp, eps)

        neq = nc + nc + NCells * (2 * nc)
        nvar = (NCells + 1) * width
        
        J = lil_matrix((neq, nvar), dtype=float)
        I_nc = np.eye(nc)
        row = 0

        # Boundary conditions
        for j in range(nc):
            J[row + j, j] = 1.0 / scale_comp[j]
        row += nc
        
        baseN = NCells * width
        for j in range(nc):
            J[row + j, baseN + nc + j] = 1.0 / scale_comp[j]
        row += nc

        # Axial discretization loop
        for k in range(1, NCells + 1):
            km = k - 1
            base_k = k * width
            base_km = km * width

            zR = FRet_Comp[k] / SumFRet_safe[k]
            zP = FPerm_Comp[km] / SumFPerm_safe[km]

            M = self.Permeance * AREA[km]

            dZRet_dFRet = (I_nc - zR[:, None]) / SumFRet_safe[k]
            dZPerm_dFPermPrev = (I_nc - zP[:, None]) / SumFPerm_safe[km]

            dFMemb_dFRet = (M[:, None] * PRetCell[k]) * dZRet_dFRet
            dFMemb_dFPermPrev = -(M[:, None] * PPermCell[km]) * dZPerm_dFPermPrev

            # Retentate mass balance
            rows = slice(row, row + nc)
            J[rows, base_k:base_k + nc] = (I_nc + dFMemb_dFRet) / scale_comp[:, None]
            J[rows, base_km:base_km + nc] = (-I_nc) / scale_comp[:, None]
            J[rows, base_km + nc:base_km + 2*nc] = dFMemb_dFPermPrev / scale_comp[:, None]
            row += nc

            # Permeate mass balance
            rows = slice(row, row + nc)
            J[rows, base_k:base_k + nc] = (-dFMemb_dFRet) / scale_comp[:, None]
            J[rows, base_km + nc:base_km + 2*nc] = (I_nc - dFMemb_dFPermPrev) / scale_comp[:, None]
            
            if k < NCells:
                J[rows, base_k + nc:base_k + 2*nc] = (-I_nc) / scale_comp[:, None]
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
    # FAST PATH: fixed-point (successive substitution). The partial-pressure
    # flux is nonlinear only through composition; freezing composition makes
    # the balance linear (the operator A of the fugacity model), and A,
    # reordered, is lower bidiagonal: each sweep is a cumulative sum of the
    # flux instead of a trust-region least-squares step. Until 25-Nov-2026
    # (SS3dy) the sweep was a back-substitution with a cached LU of A, the
    # same solution up to rounding.
    # ------------------------------------------------------------------
    def solve_partial_pressure_fast(self, x0, tol=None, maxit=400):
        """Damped fixed point at frozen composition (rung 1 of the partial-pressure model).

        Each sweep freezes the compositions, computes the flux and rebuilds the flows by cumulative sums (the linear balance
        solved exactly), then relaxes with an adaptive damping. Stops when the largest flow change is below `tol` (absolute,
        mol/s; default `inner_tol` from the simulator); raises RuntimeError after `maxit` sweeps or on non-finite flows, and
        the solver falls through to the march. Returns (x, FR, FP)."""
        # Convergence tolerance for this inner fixed point. It is an ABSOLUTE
        # error on component flows [mol/s], and it comes from the caller via
        # `inner_tol`, which the simulator derives from `iteration_tolerance`
        # (scaled by the total feed flow) -- there is no independent tolerance
        # for this solver.
        #
        # When this balance sits inside the Branch-2 outer Picard loop
        # (pressure <-> flow), the caller additionally RELAXES `inner_tol` while
        # the outer error is still large: converging the inner fixed point
        # tightly is wasted work there, because the outer loop damps the result
        # by alpha and re-solves anyway. `inner_tol` is tightened as the outer
        # error falls, so the scheme is asymptotically exact.
        if tol is None:
            tol = getattr(self, "inner_tol", None)
            if tol is None:
                # No caller-supplied tolerance (direct/standalone use).
                tol = 1e-8 * max(float(np.sum(self.FFeed)), 1.0)

        NCells = self.geom.NCells
        nc = self.nc
        width = 2 * nc
        AREA = self.geom.AREA_SEG
        PR = np.asarray(self.PRetCell, dtype=float)
        PP = np.asarray(self.PPermCell, dtype=float)

        X = np.array(x0, dtype=float).reshape((NCells + 1, width))
        FR = np.maximum(X[:, :nc], 0.0).copy()
        FP = np.maximum(X[:, nc:2 * nc], 0.0).copy()

        eps = 1e-300
        FMemb = np.zeros((NCells, nc))

        # Adaptive damping (pure substitution diverges; mirror the proven
        # fugacity-loop strategy). Nonnegativity projection + NaN guard keep
        # transient overshoots from blowing up.
        # The damping is bounded above by a RATCHET (`damp_max`). The plain
        # up/down schedule (x1.1 on success, x0.5 on failure) limit-cycles on
        # candidates whose driving force reverses locally (narrow permeate bore
        # -> permeate pressure climbing toward the retentate pressure): the
        # nonnegativity projection fights the update, the error rises, damping is
        # cut, the error then falls steadily -- and the x1.1 growth immediately
        # breaks it again. Observed: err 1.09 -> 0.42 -> 0.24 -> 0.11 -> 0.75.
        # Every time the error rises, the ceiling itself is lowered, so damping
        # can never return to a value already known to diverge; recovery is also
        # slower (x1.05) than the cut (x0.5). This converts a solve that fell
        # back to least_squares (~36 s per call) into a normal inner solve.
        # Once the ratchet has pinned damping near its floor the contraction per
        # sweep is only ~0.98, so a solve that genuinely converges needs several
        # hundred sweeps instead of ~16, overruns maxit, and FAILS -- which is
        # expensive, because it drops the caller into the least_squares fallback
        # (~36 s) and kicks the outer loop out of convergence.
        #
        # So the ceiling is allowed to recover, but only on evidence that the
        # iteration is genuinely descending rather than cycling. The two regimes
        # are cleanly separated by the length of the improving run:
        #   * limit cycle (pressure-infeasible candidates): the error alternates
        #     up/down every 1-2 sweeps;
        #   * heavily damped but converging: runs of 100-250 improving sweeps.
        # Requiring a long unbroken run before lifting the ceiling therefore
        # helps the second case without reopening the first.
        # Simply lifting the ceiling after ~10 good sweeps is NOT enough
        # separation (it restarts the limit cycle: 5.6 s -> does not finish), and
        # neither is spending the budget in units of accumulated damping instead
        # of sweeps (29007 fixed, but the infeasible candidate went 5.6 -> 29 s).
        damping = 0.5
        damp_max = 0.7
        good = 0
        err_prev = np.inf
        converged = False
        for _it in range(maxit):
            _deadline_check()   # per-candidate wall-clock budget
            if not (np.all(np.isfinite(FR)) and np.all(np.isfinite(FP))):
                break  # diverged -> caller falls back to least squares
            if self.second_order:
                _dR, _dP = self._mean_driving_force(FR, FP)
                FMemb = q_volumes(self.Permeance) * AREA[:, None] * (_dR - _dP)
            else:
                sumR = np.maximum(FR.sum(axis=1), eps)
                sumP = np.maximum(FP.sum(axis=1), eps)
                xR = FR / sumR[:, None]
                xP = FP / sumP[:, None]
                FMemb = self.Permeance * AREA[:, None] * (
                    PR[1:NCells + 1, None] * xR[1:NCells + 1]
                    - PP[0:NCells, None] * xP[0:NCells]
                )

            # A x = b with the flux frozen, by cumulative sums (same layout as
            # solve_linear_fast): F_R[k] = F_feed - sum_{l<=k} FMemb[l],
            # F_P[k] = sum_{l>k} FMemb[l], F_P[N] = 0.
            FRn = np.empty((NCells + 1, nc))
            FRn[0] = self.FFeed
            FRn[1:] = self.FFeed - np.cumsum(FMemb, axis=0)
            FPn = np.zeros((NCells + 1, nc))
            FPn[:NCells] = np.cumsum(FMemb[::-1], axis=0)[::-1]
            if not (np.all(np.isfinite(FRn)) and np.all(np.isfinite(FPn))):
                break
            err = max(np.max(np.abs(FRn - FR)), np.max(np.abs(FPn - FP)))

            if err < err_prev:
                damping = min(damping * 1.05, damp_max)
                good += 1
                if good >= _DAMP_CEILING_RECOVERY_RUN:  # unbroken descent -> lift
                    damp_max = min(damp_max * 1.2, 0.7)
                    good = 0
            else:
                damping = max(damping * 0.5, 0.02)
                damp_max = max(damping, 0.02)   # ratchet the ceiling down
                good = 0
            err_prev = err

            FR = np.maximum((1.0 - damping) * FR + damping * FRn, 0.0)
            FP = np.maximum((1.0 - damping) * FP + damping * FPn, 0.0)
            if err < tol:
                converged = True
                break

        if not converged:
            raise RuntimeError("partial-pressure fixed point did not converge")

        sol = np.zeros((NCells + 1, width))
        sol[:, :nc] = FR
        sol[:, nc:2 * nc] = FP
        x = sol.reshape(-1)

        FMemb_saved = np.zeros((NCells + 1, nc))
        FMemb_saved[1:NCells + 1, :] = FMemb
        self.last_FMemb = FMemb_saved
        return x, FR, FP

    # ------------------------------------------------------------------
    # Marching fast path (robust for extreme permeance / oversized modules)
    # ------------------------------------------------------------------
    def solve_marching_fast(self, x0=None, tol=None, it_phase1=120, it_phase2=400,
                            res_accept=None):
        """Implicit forward march with partial pressures (phi = 1); the body is
        `implicit_march`, shared with the fugacity model (see its docstring).

        Tolerance on |G - u| of the Newton outer loop (SS3eo): a COMPOSITION residual
        (dimensionless), from `march_tol`, which the simulator derives straight
        from `iteration_tolerance` -- NOT `inner_tol`, an absolute flow in mol/s.
        The 1e-6 fallback is for standalone use, with no simulator to supply a
        tolerance.
        """
        # Acceptance of the march: the simulator's iteration_tolerance (30-Nov-2026, Fase 3 of the general review,
        # SS3el); until then a fixed 1e-6, looser than the default tolerance of 1e-8. 1e-6 stays for standalone use.
        if res_accept is None:
            res_accept = getattr(self, "march_res_accept", 1e-6)
        if tol is None:
            tol = getattr(self, "march_tol", None)
            if tol is None:
                tol = 1e-6
        _cR = _cP = None
        if self.second_order:
            if self.stiffness_cutoff is not None:
                raise RuntimeError("second-order march has no stiff volumes: use stiffness_cutoff = None")
            _cR, _cP = self._mean_coefs()
        x, FR, FP, _xR, _xPc = implicit_march(
            self, np.asarray(self.FFeed, dtype=float), self.Permeance,
            np.asarray(self.geom.AREA_SEG, dtype=float),
            np.asarray(self.PRetCell, dtype=float), np.asarray(self.PPermCell, dtype=float),
            self.geom.NCells, self.nc, tol, it_phase1, it_phase2, res_accept, cR=_cR, cP=_cP)
        return x, FR, FP