"""Shell and bore pressure drop, node by node.

Moved out of `Simulator_Run_HFM` in the mechanical split of 10-Sep-2026 (step 2), same body, `self` -> `sim`. The
function reads several simulator attributes and writes `sim._pressure_violated`; its docstring lists them. The class
still exposes it as `_update_pressures`.
"""
from typing import Any, Tuple

import numpy as np

from .fontes_transporte import fonte_de_viscosidade


def update_pressures(sim, PRetCell: np.ndarray, PPermCell: np.ndarray, FRet: np.ndarray, FPerm: np.ndarray,
                     ZRet: np.ndarray, ZPerm: np.ndarray, T_guess: np.ndarray, NCells: int, 
                     props: Any, R: float) -> Tuple[np.ndarray, np.ndarray]:
    """
    Calculates the pressure drop across the membrane cells based on hydraulic correlations.
    Returns: (PRetCell, PPermCell)

    Contract with the simulator (28-Nov-2026, review of 24-Nov, item 12; list checked on the syntax tree):
    reads `sim.geometry`, `sim.feed`, `sim.EndRetentatePressure`, `sim.esquema_axial`, `sim.use_fugacity_and_Z` and the
    lagged Z `sim._Z_ret_last`, `sim._Z_perm_last` (written by `fugacities`). Writes only `sim._pressure_violated`: True
    if some pressure had to be clamped in this call. Read by `_passada_massa` (infeasible by pressure) and
    `portao.residuos_finais` (which restores the value after calling this function).
    """
    geom = sim.geometry
    K_shell = (192 * geom.NFibers * geom.DiamFiber_o * (geom.DiamShell + geom.NFibers * geom.DiamFiber_o)) / \
              (np.pi * (geom.DiamShell**2 - geom.NFibers * geom.DiamFiber_o**2)**3)
    K_bore = 128 / (np.pi * geom.DiamFiber_i**4 * geom.NFibers)

    TRetAux = T_guess[:NCells+1]
    TPermAux = T_guess[NCells+1:]

    # Reset per call: after the outer loop converges, this flag reflects the
    # CONVERGED pressure evaluation, which is the one that decides feasibility.
    sim._pressure_violated = False

    # HZ viscosity depends ONLY on composition (not on T or P), so precompute
    # it for every node at once (vectorized) instead of a per-cell function
    # call inside the sequential pressure recursion below -- that per-node
    # Python call was a hotspot. Falls back to the per-node call for other
    # viscosity methods (e.g. CoolProp), which do depend on T/P.
    #
    # 18-Sep-2026: with a transport table installed, it replaces the HZ block below; viscosity then depends on P and T
    # too. The pressures used are the ones ENTERING the call, those of the previous outer iteration (the same lag as
    # the `props.viscosity(...)` branch and the lagged Z below), which vanishes at convergence. The Reynolds cut reads
    # the same table through `_mu_dos_cortes` (Constraints_and_OF_HFM), SS3bw. 04-Oct-2026: one choice of source
    # (table, Herning-Zipperer or per-node call), `fontes_transporte.fonte_de_viscosidade`, shared with the
    # hydraulics of the converged state (code review C3).
    viscR_all = viscP_all = None
    _fonte = fonte_de_viscosidade(sim, props)
    if _fonte is not None:
        viscR_all = _fonte.viscosidade_nos(PRetCell, TRetAux, ZRet)
        viscP_all = _fonte.viscosidade_nos(PPermCell, TPermAux, ZPerm)

    # Real-gas compressibility in the volumetric-flow term (V_m = Z*R*T/P).
    # Z comes free from the fugacity CoolProp evaluation of the PREVIOUS
    # Picard iteration (weak coupling, lagged like the frozen fugacity). It is
    # applied only when use_fugacity_and_Z is on; the partial-pressure / ideal
    # branch keeps Z = 1. (At 40 bar Z~0.91, at 100 bar Z~0.81, so the ideal
    # form overestimates the drop by ~9-19%.)
    _useZ = bool(sim.use_fugacity_and_Z) and getattr(sim, "_Z_ret_last", None) is not None
    _ZR = np.asarray(sim._Z_ret_last, dtype=float) if _useZ else None
    _ZP = np.asarray(sim._Z_perm_last, dtype=float) if _useZ else None

    if sim.EndRetentatePressure is None and getattr(sim, "esquema_axial", "upwind") == "segunda_ordem":
        # SECOND ORDER (proposal of 23-Oct-2026). The simulator equations, dP/dz = -/+ K mu Z R T F / P, are exactly
        # d(P^2)/dz = -/+ 2 K mu Z R T F; the right-hand side integrated by the trapezoidal rule between nodes k-1 and k:
        #   P_R[k]^2 = P_R[k-1]^2 - K_s dz (g_R[k-1] + g_R[k]),  P_P[k]^2 = P_P[k-1]^2 + K_b dz (g_P[k-1] + g_P[k]),
        # g = mu Z R T F at the nodes (F_P[N] = 0 at the sealed end). Same caps as the upwind branch.
        _Ks = np.asarray(K_shell).item(); _Kb = np.asarray(K_bore).item()
        gR = np.empty(NCells + 1); gP = np.empty(NCells + 1)
        for k in range(NCells + 1):
            muR = viscR_all[k] if viscR_all is not None else props.viscosity(ZRet[k], T=TRetAux[k], P=PRetCell[k])
            muP = viscP_all[k] if viscP_all is not None else props.viscosity(ZPerm[k], T=TPermAux[k], P=PPermCell[k])
            gR[k] = muR * (_ZR[k] if _ZR is not None else 1.0) * R * TRetAux[k] * FRet[k]
            gP[k] = muP * (_ZP[k] if _ZP is not None else 1.0) * R * TPermAux[k] * FPerm[k]
        for k in range(1, NCells + 1):
            dz = geom.dz[k-1]
            q2R = PRetCell[k-1] ** 2 - _Ks * dz * (gR[k-1] + gR[k])
            q2P = PPermCell[k-1] ** 2 + _Kb * dz * (gP[k-1] + gP[k])
            PRetCell[k] = np.sqrt(q2R) if q2R > 0.0 else np.nan
            PPermCell[k] = np.sqrt(q2P) if q2P > 0.0 else np.nan
            _Pcap = sim.feed.pressure
            if not np.isfinite(PPermCell[k]):
                sim._pressure_violated = True
                PPermCell[k] = _Pcap
            elif PPermCell[k] > _Pcap:
                # 17-Dec-2026 (task 88, SS3fb): iterate clamp only, not a verdict. Measured: without it one of 234
                # candidates times out. Still active on the converged profile, the final gate raises SimulationNotConverged
                # (the gate's pressure residual cannot see it, because it recomputes with this same clamp).
                PPermCell[k] = _Pcap
            if not np.isfinite(PRetCell[k]):
                sim._pressure_violated = True
                PRetCell[k] = _Pcap
            if PRetCell[k] <= 0.0:   # 17-Dec-2026 (task 88, SS3fb): P_R <= P_P is no longer a violation
                sim._pressure_violated = True
                PRetCell[k] = PPermCell[k] * (1.0 + 1e-4)
    elif sim.EndRetentatePressure is None:
        # UPWIND ON BOTH SIDES (30-Sep-2026, author's decision; SS3cd). The pressure drop of volume k uses the state of
        # the stream LEAVING it, like the mass and energy balances and Figure S1 of the Supplemental Material: the
        # retentate leaves through node k, the permeate through node k-1 (counter-current). Before, the permeate used
        # node k, the one ENTERING the volume.
        for k in range(1, NCells+1):
            j = k - 1   # node through which the permeate leaves volume k
            viscVRet = viscR_all[k] if viscR_all is not None else props.viscosity(ZRet[k], T=TRetAux[k], P=PRetCell[k])
            viscVPerm = viscP_all[j] if viscP_all is not None else props.viscosity(ZPerm[j], T=TPermAux[j], P=PPermCell[j])
            zr = _ZR[k] if _ZR is not None else 1.0
            zp = _ZP[j] if _ZP is not None else 1.0
            dPCellRet = np.asarray(K_shell).item() * viscVRet * zr * R * TRetAux[k] * FRet[k] / PRetCell[k] * geom.dz[k-1]
            dPCellPerm = np.asarray(K_bore).item() * viscVPerm * zp * R * TPermAux[j] * FPerm[j] / PPermCell[j] * geom.dz[k-1]
            PRetCell[k] = PRetCell[k-1] - dPCellRet
            PPermCell[k] = PPermCell[k-1] + dPCellPerm
            _Pcap = sim.feed.pressure
            if not np.isfinite(PPermCell[k]):
                sim._pressure_violated = True
                PPermCell[k] = _Pcap
            elif PPermCell[k] > _Pcap:
                # 17-Dec-2026 (task 88, SS3fb): iterate clamp only, not a verdict. Measured: without it one of 234
                # candidates times out. Still active on the converged profile, the final gate raises SimulationNotConverged
                # (the gate's pressure residual cannot see it, because it recomputes with this same clamp).
                PPermCell[k] = _Pcap
            if not np.isfinite(PRetCell[k]):
                sim._pressure_violated = True
                PRetCell[k] = _Pcap
            if PRetCell[k] <= 0.0:   # 17-Dec-2026 (task 88, SS3fb): P_R <= P_P is no longer a violation
                sim._pressure_violated = True
                PRetCell[k] = PPermCell[k] * (1.0 + 1e-4)
    else:
        # Preserved exactly as in original source (uses sim.PFeed)
        dPCellRet = (sim.feed.pressure - sim.EndRetentatePressure) / NCells
        dPCellPerm = 0
        for k in range(1, NCells+1):
            PRetCell[k] = PRetCell[k-1] - dPCellRet
            PPermCell[k] = PPermCell[k-1] + dPCellPerm

    return PRetCell, PPermCell
