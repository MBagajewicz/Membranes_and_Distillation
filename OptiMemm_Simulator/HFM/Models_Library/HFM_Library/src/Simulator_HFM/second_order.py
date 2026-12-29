"""Second-order axial scheme: driving force at the mean state of each volume.

`Second-Order` branch of the private repository, 26-Oct-2026. Proposal in `docs/Proposta_Segunda_Ordem_Simulador_23out.docx`,
verification in `docs/Verificacao_Ordem_Estabilidade_Certificacao_26out.docx`.

The usual scheme ('upwind') evaluates the flux of volume k (nodes k-1 and k) at the OUTLET state of each stream:
retentate at node k, permeate at node k-1. It is implicit Euler per stream, first order. Here the flux of volume k uses
the MEAN STATE of the volume (implicit midpoint rule), second order:

    J_k,i = Q_i A_k ( phiR_k,i * xR_k,i * PR_k  -  phiP_k,i * yP_k,i * PP_k )

    xR_k = (F_R[k-1] + F_R[k]) normalized,   yP_k = (F_P[k-1] + F_P[k]) normalized,
    phiR_k, phiP_k = means of the phi of the two nodes,
    PR_k, PP_k = mean pressure of the volume (see `mean_pressure`).

Last volume: F_P[N] = 0, the mean of the permeate flows gives the composition of node N-1, and the permeate phi used is
that of node N-1 (node N has no composition of its own). The error is O(h) in one volume, O(h^2) overall.

Permeate composition of the last volume (17-Dec-2026, task 84, SIMULATOR_CHANGELOG SS3fa). TIP_COMPOSITION =
'ytip_last' (default) takes the mean of the compositions of node N-1 and of the tip, yP_N = (y[N-1] + y_tip)/2, with
y_tip = J/sum J of the local flux at node N, computed in every evaluation from the current retentate state at node N
(`ytip_from_retentate`, the same closure as `tip_composition`, with the phi of the pass); 'mean_flows' is the mean of the
flows above, bit for bit the former code. 'half_volume' (21-Dec-2026, task 102, SS3fj; author's decision, the form of
docs/Report_Segunda_Ordem_21dez.docx) takes in EVERY volume the mean of the compositions of its two nodes,
yP_k = (y[k] + y[k+1])/2 with y[j] = F_P[j]/sum F_P[j] and y[N] = y_tip; without driving force at the tip (no y_tip)
it falls back to the mean of the flows in every volume. Measured on the six reference optima with N = 20 (tools/ponta_ytip_14dez/resumo_volumes.txt): the mean of
the flows has, in the last volume, an error of opposite sign to that of volumes 1 to N-1 that cancels 48 to 181 % of it;
with y_tip that peak goes away, y_P errs about 5 times less and x_R 1.4 to 3 times more. Where the tip has no driving
force left (sum_i fR_i / (phiP_i PP) <= 1, in partial pressures P_R[N] <= P_P[N]) y_tip does not exist and the mean of the
flows is used. In 234 candidates with fugacity, extreme ones included, no converged profile had P_R/P_P below 1.06
(tools/criterio_pressao_17dez/; the sum with the phi was not computed), so this guards intermediate iterates.

Permeate profile near the sealed end (27-Oct-2026, docs/Plano_Numerico_Resultados_27out.docx): where F_P -> 0, the
composition of the mean flows of each volume errs by O(h/j) in the integrand (j = volumes counted from the tip), so the
y_P profile is first order in L-inf (maximum at node N-1) and of order 3/2 in L2; x_R(L), the flows, the pressures and
the other profiles stay second order. Averaging the compositions with the limit composition at node N corrects y_P but
multiplies the x_R error by 5 to 10 in the scenarios; the closure above was kept by the author's decision (27-Oct). The
sign of the discretization error is not fixed and is no certification argument.

Permeate temperature at the sealed end (03-Nov-2026, SIMULATOR_CHANGELOG SS3dj; docs/Equacionamento_Discreto_SO_03nov.docx,
section 4). In second order T_P[N] enters the last volume (through the mean and through U), so it needs an equation. In
the continuous model (F_P h_P)(L) = 0 already holds because F_P(L) = 0, and T_P(L) is fixed by the regularity of the
permeate energy ODE, which has a regular singular point at z = L. The limit of the energy integrated from the tip to z
gives the exact condition
    J [h(T_P, P_P, y_tip) - h_M(T_R, P_R, y_tip)] = U (T_R - T_P)   at z = L,
with y_tip the composition of the local flux (`tip_composition`). TIP_CLOSURE = 'balance' (default) imposes it at
node N; 'extrapolation' is the closure of 26-Oct, T_P[N] - 2 T_P[N-1] + T_P[N-2] = 0, kept for comparison. Without
positive flux at the tip (dead zone) the condition degenerates and the simulator falls back to the extrapolation.

Everything here is a pure function of arrays: the mass balances (partial pressure and fugacity), the implicit march and
the residual gate use the same functions, so there are not two formulas for the same flux.
"""
import numpy as np

SCHEMES = ("upwind", "second_order")
MEAN_P_RULES = ("integral", "arithmetic")
TIP_CLOSURES = ("balance", "extrapolation")
TIP_COMPOSITIONS = ("half_volume", "ytip_last", "mean_flows")


# Permeance per volume (17-Dec-2026, task 80, SIMULATOR_CHANGELOG SS3fd). Q is either the fixed vector (nc,) or, with a
# state-dependent membrane (Arrhenius, Saberi), a profile (N+1, nc): rows 0..N-1 are the volumes, evaluated at the mean
# state of each volume, and row N is the sealed end, evaluated at the state of node N, where the local tip flux is
# (y_tip, tip energy balance; author's decision of 17-Dec-2026: the tip does not take the Q of the last volume).
# For a fixed vector the three helpers return Q itself, so the arithmetic is the former one, bit for bit.
def q_volume(Q, k):
    """Permeance of volume k (0-based): Q itself if fixed (nc,), row k of the profile (N+1, nc) otherwise."""
    return Q if np.ndim(Q) == 1 else Q[k]


def q_volumes(Q):
    """Permeance of the volumes, broadcastable against (N, nc): (1, nc) if fixed, rows 0..N-1 of the profile otherwise."""
    Q = np.asarray(Q, dtype=float)
    return Q[None, :] if Q.ndim == 1 else Q[:-1]


def q_tip(Q):
    """Permeance of the local flux at the sealed end: Q itself if fixed; row N of the profile (state of node N)."""
    return Q if np.ndim(Q) == 1 else Q[-1]


def tip_closure_root(num, b, itmax=200):
    """Root S >= 0 of the sealed-end closure g(S) = sum_i num_i / (S + b_i) - 1, row by row.

    num, b: (n, nc), with num_i = Q_i fR_i and b_i = Q_i phiP_i PP [both per area]. g is convex and strictly decreasing
    for S >= 0, with g(inf) = -1, so a row has a positive root, and only one, if and only if g(0) > 0. Newton from S = 0
    climbs without passing the root (convexity); each row stops when |dS| <= 1e-15 S, at most `itmax` steps. Rows
    without driving force (g(0) <= 0) keep S = 0. Returns (S (n,), has_flux (n,) bool).

    One implementation of the closure for the scalar simulator (`tip_composition`) and the batch
    (`HFM/Batch/hfm_lote_so.y_tip`) since 28-Nov-2026 (review of 24-Nov, item 8, SS3eg). Two copies remain on purpose:
    the numba kernel `HFM/Batch/nucleo_so_nb.marcha_mid` (numba cannot call this function; same Newton and the same
    stopping test, written as loops) and the LMPD bisection `Simulator_State_LMPD.weller_steiner` (item 21 of the
    review, which waits for the LMPD front).
    """
    num = np.asarray(num, dtype=float)
    b = np.asarray(b, dtype=float)
    tem = (num / b).sum(1) - 1.0 > 0.0
    S = np.zeros(num.shape[0])
    active = tem.copy()
    for _ in range(int(itmax)):
        if not active.any():
            break
        idx = np.flatnonzero(active)
        den = S[idx, None] + b[idx]
        g = (num[idx] / den).sum(1) - 1.0
        dS = g / (num[idx] / den ** 2).sum(1)
        S[idx] = S[idx] + dS
        active[idx[np.abs(dS) <= 1e-15 * S[idx]]] = False
    return S, tem


def tip_composition(Q, fR, PP, phiP=None, phiP_de_y=None, itmax=50, tol=1e-13):
    """Local permeate composition and flux at the sealed end, where F_P = 0 and the permeate is only the gas that just
    crossed the membrane: y_i = J_i / S, S = sum_i J_i, with J_i = Q_i (fR_i - phiP_i y_i PP). Eliminating J_i,

        y_i(S) = Q_i fR_i / (S + Q_i phiP_i PP),      g(S) = sum_i y_i(S) - 1 = 0.

    g is convex and strictly decreasing for S >= 0, with g(inf) = -1: there is a positive root, and only one, if and
    only if g(0) = sum_i fR_i / (phiP_i PP) - 1 > 0 (driving force left at the tip). Newton from S = 0 climbs without
    passing the root, by convexity (iteration stops at |dS| <= 1e-15 S, at most 200 steps). With `phiP_de_y`, phiP(y)
    is updated by a fixed point (weak dependence on y; tolerance `tol` on y, at most `itmax` passes). Same computation
    as `y_tip` of the batch (HFM/Batch/hfm_lote_so.py).

    Q: permeances (nc,); fR: retentate fugacities (or partial pressures) at node N (nc,) [Pa]; PP: permeate pressure at
    node N [Pa]; phiP: starting permeate fugacity coefficients (nc,), or None for phi = 1 (partial pressure);
    phiP_de_y: function y -> phiP (nc,), or None for a fixed phi.
    Returns dict(y, J, S, it), with J the component flux per area and S = sum J, or None without positive flux.
    """
    Q = np.asarray(Q, dtype=float)
    fR = np.asarray(fR, dtype=float)
    PP = float(PP)
    phi = np.ones_like(Q) if phiP is None else np.asarray(phiP, dtype=float)
    num = Q * fR
    y = None
    it = 0
    for it in range(1, int(itmax) + 1):
        b = Q * phi * PP
        if not (np.all(np.isfinite(b)) and np.all(np.isfinite(num)) and np.all(b > 0.0)):
            return None
        if not (np.sum(num / b) - 1.0 > 0.0):
            return None
        S = tip_closure_root(num[None, :], b[None, :])[0][0]
        y_new = num / (S + b)
        y_new = y_new / y_new.sum()
        if phiP_de_y is None:
            y = y_new
            break
        has_converged = y is not None and np.max(np.abs(y_new - y)) <= tol
        y = y_new
        phi = np.asarray(phiP_de_y(y), dtype=float)
        if has_converged:
            break
    J = Q * (fR - phi * y * PP)
    S = float(J.sum())
    if not (S > 0.0):
        return None
    return dict(y=y, J=J, S=S, it=it)


def mean_pressure(a, b, mode="integral"):
    """Mean pressure of the volume between nodes a and b [Pa].

    'integral'  : (1/h) * integral of P over the volume when P^2 is linear between the nodes (what the pressure-drop
                  equation in P^2 gives with mu Z R T F nearly constant in the volume): (2/3)(b^3 - a^3)/(b^2 - a^2),
                  computed in the factored form (2/3)(a^2 + ab + b^2)/(a + b), the same as the batch
                  (HFM/Batch/hfm_lote_so.media_int). The difference form lost about eps/delta relative, delta = |b - a|/a
                  (2e-11 at the optima; 1e-4 with delta = 1e-12); the factored form does not cancel and also holds for
                  a == b (returns a). 10-Nov-2026, SS3dk. Second order like the arithmetic mean, and it follows the
                  pressure layer at the outlet of choked bores (verification of 26-Oct, section 2.3).
    'arithmetic': (a + b)/2.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if mode == "arithmetic":
        return 0.5 * (a + b)
    if mode != "integral":
        raise ValueError(f"unknown mean of the pressure: {mode!r} (use {MEAN_P_RULES})")
    s = a + b
    ok = s > 0.0
    return np.where(ok, (2.0 / 3.0) * (a * a + a * b + b * b) / np.where(ok, s, 1.0), 0.5 * s)


def mean_compositions(FR, FP, y_tip=None, nodal=False):
    """Mean compositions per volume (N, nc) and the sums of the mean flows (N,). Negative permeate flows (intermediate
    iterates) count as zero, as in the rest of the simulator. With `y_tip` (nc,), the permeate composition of the last
    volume is the mean of the compositions of node N-1 and of the tip, (y[N-1] + y_tip)/2 (TIP_COMPOSITION =
    'ytip_last'); with `nodal` and `y_tip`, every volume takes the mean of the compositions of its two nodes, with
    y[N] = y_tip (TIP_COMPOSITION = 'half_volume', SS3fj). The sums sP stay those of the flows."""
    FR = np.asarray(FR, dtype=float)
    FP = np.maximum(np.asarray(FP, dtype=float), 0.0)
    mR = 0.5 * (FR[:-1] + FR[1:])
    sR = mR.sum(axis=1)
    mP = 0.5 * (FP[:-1] + FP[1:])
    sP = mP.sum(axis=1)
    okR = sR > 1e-300
    xR = np.where(okR[:, None], mR / np.where(okR, sR, 1.0)[:, None],
                  FR[1:] / np.maximum(FR[1:].sum(axis=1), 1e-300)[:, None])
    okP = sP > 1e-300
    yP = np.where(okP[:, None], mP / np.where(okP, sP, 1.0)[:, None], 0.0)
    if nodal and y_tip is not None:
        sn = FP[:-1].sum(axis=1)
        y = np.where(sn[:, None] > 1e-300, FP[:-1] / np.where(sn > 1e-300, sn, 1.0)[:, None], 0.0)
        y = np.vstack([y, np.asarray(y_tip, dtype=float)[None, :]])
        m = 0.5 * (y[:-1] + y[1:])
        sm = m.sum(axis=1)
        yP = np.where(sm[:, None] > 1e-300, m / np.where(sm > 1e-300, sm, 1.0)[:, None], 0.0)
        return xR, yP, sR, sP
    if y_tip is not None:
        sN = FP[-2].sum()
        if sN > 1e-300:
            m = 0.5 * (FP[-2] / sN + np.asarray(y_tip, dtype=float))
            yP[-1] = m / m.sum()
    return xR, yP, sR, sP


def ytip_from_retentate(FRN, PRN, PPN, Q, phiRN=None, phiPN=None, derivative=False):
    """Composition of the local flux at the sealed end from the retentate flows at node N, y_i = a_i / (S + b_i) with
    a_i = Q_i phiR_i xR_i PR, b_i = Q_i phiP_i PP and S the root of sum_i a_i / (S + b_i) = 1 (`tip_closure_root`).
    phi frozen (1 without fugacity). Returns (y (nc,), dy/dF_R[N] (nc, nc) or None), or (None, None) without driving force
    at the tip. Derivative by the implicit function: dS/da_j = [1/(S + b_j)] / sum_i a_i/(S + b_i)^2,
    dy_i/da_j = delta_ij/(S + b_i) - a_i dS/da_j / (S + b_i)^2, da_i/dF_j = Q_i phiR_i PR (delta_ij - x_i) / sum F."""
    F = np.maximum(np.asarray(FRN, dtype=float), 0.0)
    sF = F.sum()
    if not sF > 1e-300:
        return None, None
    Q = np.asarray(Q, dtype=float)
    x = F / sF
    phR = np.ones_like(Q) if phiRN is None else np.asarray(phiRN, dtype=float)
    phP = np.ones_like(Q) if phiPN is None else np.asarray(phiPN, dtype=float)
    a = Q * phR * x * float(PRN)
    b = Q * phP * float(PPN)
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b)) and np.all(b > 0.0)):
        return None, None
    S, tem = tip_closure_root(a[None, :], b[None, :])
    if not tem[0]:
        return None, None
    d = S[0] + b
    y = a / d
    if not derivative:
        return y, None
    w = a / d ** 2
    dSda = (1.0 / d) / w.sum()
    dyda = np.diag(1.0 / d) - np.outer(w, dSda)
    dadF = (Q * phR * float(PRN))[:, None] * (np.eye(len(Q)) - x[:, None]) / sF
    return y, dyda @ dadF


def mean_coefficients(PR, PP, phiR=None, phiP=None, nc=None, mode_P="integral"):
    """Coefficients of the driving force of each volume, (N, nc): cR = phiR_mean * PR_mean and cP = phiP_mean * PP_mean, so
    that J = Q A (cR * xR_mean - cP * yP_mean). Without phi (partial pressure), phi = 1."""
    PR = np.asarray(PR, dtype=float)
    PP = np.asarray(PP, dtype=float)
    PRm = mean_pressure(PR[:-1], PR[1:], mode_P)
    PPm = mean_pressure(PP[:-1], PP[1:], mode_P)
    if phiR is None:
        n = int(nc)
        return np.repeat(PRm[:, None], n, axis=1), np.repeat(PPm[:, None], n, axis=1)
    phiR = np.asarray(phiR, dtype=float)
    phiP = np.asarray(phiP, dtype=float)
    phiRm = 0.5 * (phiR[:-1] + phiR[1:])
    phiPm = 0.5 * (phiP[:-1] + phiP[1:])
    phiPm[-1] = phiP[-2]
    return phiRm * PRm[:, None], phiPm * PPm[:, None]


def stiff_volumes(Q, AREA, cR, cP, sR, sP, cutoff):
    """Volumes where the midpoint loses damping: h*lambda > cut in some stream, with lambda_R = max_i Q_i A_k cR_k,i /
    sum mean F_R and lambda_P likewise on the permeate. The midpoint is A-stable and not L-stable: the amplification
    factor (1 - h lambda/2)/(1 + h lambda/2) is negative for h lambda > 2. In those volumes the scheme falls back to
    implicit Euler (L-stable), which keeps the global order because the number of stiff volumes does not grow with N
    (verification of 26-Oct, section 3). Returns a boolean mask (N,), or None without a cut."""
    if cutoff is None:
        return None
    Qv = q_volumes(Q)
    A = np.asarray(AREA, dtype=float)
    hlR = (Qv * A[:, None] * cR).max(axis=1) / np.maximum(sR, 1e-300)
    hlP = (Qv * A[:, None] * cP).max(axis=1) / np.maximum(sP, 1e-300)
    return np.maximum(hlR, hlP) > float(cutoff)


def driving_force(FR, FP, PR, PP, Q, AREA, phiR=None, phiP=None, mode_P="integral", stiffness_cutoff=None, ytip_last=False,
                 half_volume=False):
    """Driving force per volume in the second-order scheme, as two arrays (N, nc) [Pa]: dR_k = cR_k * xR_k and
    dP_k = cP_k * yP_k, J_k = Q A_k (dR_k - dP_k). In stiff volumes (see `stiff_volumes`), the upwind values
    (retentate at node k, permeate at node k-1). Also returns the mask of the stiff volumes (or None). `ytip_last`: the
    last volume's permeate with y_tip of the current retentate at node N (`mean_compositions`, `ytip_from_retentate`).
    `half_volume` (with `ytip_last`): every volume's permeate is the mean of the compositions of its two nodes (SS3fj)."""
    FR = np.asarray(FR, dtype=float)
    FP = np.asarray(FP, dtype=float)
    nc = FR.shape[1]
    y_tip = None
    if ytip_last:
        y_tip, _ = ytip_from_retentate(FR[-1], np.asarray(PR, dtype=float)[-1], np.asarray(PP, dtype=float)[-1], q_tip(Q),
                                       None if phiR is None else np.asarray(phiR, dtype=float)[-1],
                                       None if phiP is None else np.asarray(phiP, dtype=float)[-1])
    xR, yP, sR, sP = mean_compositions(FR, FP, y_tip, nodal=half_volume)
    cR, cP = mean_coefficients(PR, PP, phiR, phiP, nc, mode_P)
    dR = cR * xR
    dP = cP * yP
    stiff = stiff_volumes(Q, AREA, cR, cP, sR, sP, stiffness_cutoff)
    if stiff is not None and stiff.any():
        PRn = np.asarray(PR, dtype=float)
        PPn = np.asarray(PP, dtype=float)
        FRp = FR
        FPp = np.maximum(FP, 0.0)
        xRn = FRp / np.maximum(FRp.sum(axis=1), 1e-300)[:, None]
        sPn = FPp.sum(axis=1)
        yPn = np.where((sPn > 1e-300)[:, None], FPp / np.where(sPn > 1e-300, sPn, 1.0)[:, None], 0.0)
        if phiR is None:
            uR = PRn[1:, None] * xRn[1:]
            uP = PPn[:-1, None] * yPn[:-1]
        else:
            uR = np.asarray(phiR, dtype=float)[1:] * PRn[1:, None] * xRn[1:]
            uP = np.asarray(phiP, dtype=float)[:-1] * PPn[:-1, None] * yPn[:-1]
        dR = np.where(stiff[:, None], uR, dR)
        dP = np.where(stiff[:, None], uP, dP)
    return dR, dP, stiff
