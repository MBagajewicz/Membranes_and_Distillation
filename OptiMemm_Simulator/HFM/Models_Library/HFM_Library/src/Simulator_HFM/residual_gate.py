"""Final residual gate: is the state returned by the simulator really a solution of the equations?

Code review of 04-Oct-2026, items C1 and B4. Each rung of the ladder (fixed point, march, least squares) has its own
stopping criterion, and none checked the FINAL state against the model equations: least squares accepted `success`
with a global imbalance above 1e-6, the Branch 3 criterion did not look at the pressure, and the energy Newton accepted
a residual up to 1e-3. Here the final state is checked at once, and the simulator sends the candidate to the next rung
when a measure exceeds its limit; with the ladder exhausted the candidate is UNRESOLVED, never infeasible.

The measures, all dimensionless:

  mass_global   max_i |F_feed,i - F_R,out,i - F_P,out,i| / total F_feed
  mass_cells  max_k,i of the balance of cell k on both sides, with the SIGNED flux, / total F_feed
  permeation_law  max_k,i |J_k,i - Q_i A_k (f_R,k,i - f_P,k-1,i)| / max |J|  (upwind; partial pressures without
                 fugacity; in second order, the mean-state fugacities of the volume, second_order.driving_force)
  pressure        max |P - pressure_drop(F)| / P_feed, recomputing the pressure drop at the final flows
  energy_balance        norm of the scaled energy residual at the solution returned by the solver
  permeance_profile     max_k,i |Q(final state) - Q used in the last pass| / Q, state-dependent membrane only (author's
                 decision of 17-Dec-2026, SIMULATOR_CHANGELOG SS3ff); absent with a constant permeance

The limits sit far above what a converged state shows (measured on the 21 golden-master candidates and the six optima;
see SIMULATOR_CHANGELOG) and far below what a solver that stopped in the wrong place leaves.
"""
import numpy as np

from .second_order import q_volumes

LIMITS = {
    'mass_global': 1e-6,
    'mass_cells': 1e-6,
    'permeation_law': 1e-3,
    'pressure': 1e-4,
    'energy_balance': 1e-5,
    'permeance_profile': 1e-6,
}


def final_residuals(sim, FFeed, FR, FP, J, Q, AREA_SEG, fR, fP, PR, PP, ZR, ZP, T_guess, NCells, props, R,
                    uses_fugacity, energy_residual, mean_driving_force=None):
    """Residual measures of the final state (dict name -> value).

    FR, FP: component flows at the nodes, one tube [mol/s]; J: component flux of cell k (row 0 unused), signed; fR, fP:
    nodal fugacities [Pa] (used only with `uses_fugacity`); PR, PP: nodal pressures [Pa]; T_guess: the temperatures
    the mass balance used [K]; energy_residual: final norm of the energy solver, or None. mean_driving_force: in second order,
    (dR, dP) of the mean state of each volume, (N, nc), from `second_order.driving_force`; the permeation law is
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
    scale = max(float(FFeed.sum()), 1e-300)
    N = int(NCells)
    out = {}

    out['mass_global'] = float(np.max(np.abs(FFeed - FR[N] - FP[0]))) / scale
    cel_R = np.abs(FR[:-1] - FR[1:] - J[1:])
    cel_P = np.abs(FP[:-1] - FP[1:] - J[1:])
    out['mass_cells'] = float(max(cel_R.max(), cel_P.max())) / scale

    A = np.asarray(AREA_SEG, dtype=float)
    if uses_fugacity:
        dR, dP = np.asarray(fR, dtype=float), np.asarray(fP, dtype=float)
    else:
        dR = PR[:, None] * np.asarray(ZR, dtype=float)
        dP = PP[:, None] * np.asarray(ZP, dtype=float)
    if mean_driving_force is not None:
        # Q of the volumes, (N, nc) with a state-dependent membrane, (1, nc) if fixed (SS3fd, `second_order.q_volumes`)
        predicted = q_volumes(Q) * A[:, None] * (np.asarray(mean_driving_force[0], dtype=float)
                                                - np.asarray(mean_driving_force[1], dtype=float))
    else:
        predicted = q_volumes(Q) * A[:, None] * (dR[1:N + 1] - dP[0:N])
    out['permeation_law'] = float(np.max(np.abs(J[1:N + 1] - predicted))) / max(float(np.max(np.abs(J[1:N + 1]))),
                                                                             1e-300)

    if sim.pressure_drop:
        _flag = getattr(sim, "_pressure_violated", False)
        try:
            PRn, PPn = sim._update_pressures(PR.copy(), PP.copy(), FR.sum(axis=1), FP.sum(axis=1), ZR, ZP,
                                             np.asarray(T_guess, dtype=float), N, props, R)
        finally:
            sim._pressure_violated = _flag
        out['pressure'] = float(max(np.max(np.abs(PRn - PR)), np.max(np.abs(PPn - PP)))) / float(PR[0])

    if energy_residual is not None:
        out['energy_balance'] = float(energy_residual)
    return out


def violations(residuals, limits=None):
    """{name: (value, limit)} of the measures beyond their limit. NaN counts as beyond."""
    limits = LIMITS if limits is None else limits
    return {k: (v, limits[k]) for k, v in residuals.items() if k in limits and not (v <= limits[k])}
