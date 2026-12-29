"""Final residual gate: is the state returned by the simulator really a solution of the equations?

Code review of 04-Oct-2026, items C1 and B4. Each rung of the ladder (fixed point, march, least squares) has its own
stopping criterion, and none checked the FINAL state against the model equations: least squares accepted `success`
with a global imbalance above 1e-6, the Branch 3 criterion did not look at the pressure, and the energy Newton accepted
a residual up to 1e-3. Here the final state is checked at once, and the simulator sends the candidate to the next rung
when a measure exceeds its limit; with the ladder exhausted the candidate is UNRESOLVED, never infeasible.

The measures, all dimensionless:

  massa_global   max_i |F_feed,i - F_R,out,i - F_P,out,i| / total F_feed
  massa_celulas  max_k,i of the balance of cell k on both sides, with the SIGNED flux, / total F_feed
  lei_permeacao  max_k,i |J_k,i - Q_i A_k (f_R,k,i - f_P,k-1,i)| / max |J|  (upwind; partial pressures without
                 fugacity; in second order, the mean-state fugacities of the volume, segunda_ordem.forca_motriz)
  pressao        max |P - pressure_drop(F)| / P_feed, recomputing the pressure drop at the final flows
  energia        norm of the scaled energy residual at the solution returned by the solver
  permeancia     max_k,i |Q(final state) - Q used in the last pass| / Q, state-dependent membrane only (author's
                 decision of 17-Dec-2026, SIMULATOR_CHANGELOG SS3ff); absent with a constant permeance

The limits sit far above what a converged state shows (measured on the 21 golden-master candidates and the six optima;
see SIMULATOR_CHANGELOG) and far below what a solver that stopped in the wrong place leaves.
"""
import numpy as np

from .segunda_ordem import q_volumes

LIMITES = {
    'massa_global': 1e-6,
    'massa_celulas': 1e-6,
    'lei_permeacao': 1e-3,
    'pressao': 1e-4,
    'energia': 1e-5,
    'permeancia': 1e-6,
}


def residuos_finais(sim, FFeed, FR, FP, J, Q, AREA_SEG, fR, fP, PR, PP, ZR, ZP, T_guess, NCells, props, R,
                    usa_fugacidade, residuo_energia, forca_media=None):
    """Residual measures of the final state (dict name -> value).

    FR, FP: component flows at the nodes, one tube [mol/s]; J: component flux of cell k (row 0 unused), signed; fR, fP:
    nodal fugacities [Pa] (used only with `usa_fugacidade`); PR, PP: nodal pressures [Pa]; T_guess: the temperatures
    the mass balance used [K]; residuo_energia: final norm of the energy solver, or None. forca_media: in second order,
    (dR, dP) of the mean state of each volume, (N, nc), from `segunda_ordem.forca_motriz`; the permeation law is
    checked with them instead of the upwind ones.

    Contract with the simulator (28-Nov-2026, review of 24-Nov, item 12; list checked on the syntax tree):
    reads `sim.pressure_drop`; calls `sim._update_pressures` for the pressure-drop residual and, since that call
    rewrites `sim._pressure_violated`, restores the flag. The net effect on the simulator is none.
    """
    FFeed = np.asarray(FFeed, dtype=float)
    FR = np.asarray(FR, dtype=float)
    FP = np.asarray(FP, dtype=float)
    J = np.asarray(J, dtype=float)
    PR = np.asarray(PR, dtype=float)
    PP = np.asarray(PP, dtype=float)
    escala = max(float(FFeed.sum()), 1e-300)
    N = int(NCells)
    out = {}

    out['massa_global'] = float(np.max(np.abs(FFeed - FR[N] - FP[0]))) / escala
    cel_R = np.abs(FR[:-1] - FR[1:] - J[1:])
    cel_P = np.abs(FP[:-1] - FP[1:] - J[1:])
    out['massa_celulas'] = float(max(cel_R.max(), cel_P.max())) / escala

    A = np.asarray(AREA_SEG, dtype=float)
    if usa_fugacidade:
        dR, dP = np.asarray(fR, dtype=float), np.asarray(fP, dtype=float)
    else:
        dR = PR[:, None] * np.asarray(ZR, dtype=float)
        dP = PP[:, None] * np.asarray(ZP, dtype=float)
    if forca_media is not None:
        # Q of the volumes, (N, nc) with a state-dependent membrane, (1, nc) if fixed (SS3fd, `segunda_ordem.q_volumes`)
        previsto = q_volumes(Q) * A[:, None] * (np.asarray(forca_media[0], dtype=float)
                                                - np.asarray(forca_media[1], dtype=float))
    else:
        previsto = q_volumes(Q) * A[:, None] * (dR[1:N + 1] - dP[0:N])
    out['lei_permeacao'] = float(np.max(np.abs(J[1:N + 1] - previsto))) / max(float(np.max(np.abs(J[1:N + 1]))),
                                                                             1e-300)

    if sim.pressure_drop:
        _flag = getattr(sim, "_pressure_violated", False)
        try:
            PRn, PPn = sim._update_pressures(PR.copy(), PP.copy(), FR.sum(axis=1), FP.sum(axis=1), ZR, ZP,
                                             np.asarray(T_guess, dtype=float), N, props, R)
        finally:
            sim._pressure_violated = _flag
        out['pressao'] = float(max(np.max(np.abs(PRn - PR)), np.max(np.abs(PPn - PP)))) / float(PR[0])

    if residuo_energia is not None:
        out['energia'] = float(residuo_energia)
    return out


def violacoes(residuos, limites=None):
    """{name: (value, limit)} of the measures beyond their limit. NaN counts as beyond."""
    limites = LIMITES if limites is None else limites
    return {k: (v, limites[k]) for k, v in residuos.items() if k in limites and not (v <= limites[k])}
