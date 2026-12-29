"""Reuse of the converged profile of one candidate as the starting guess of the next.

Moved out of `Simulator_Run_HFM` in the mechanical split of 10-Sep-2026 with the same body (it was a @staticmethod).
`SimulatorRunHFM` still exposes it as `_interpolate_warm_start`.
"""
import numpy as np


def interpolate_warm_start(ws, NCells, n_comp):
    """Map a warm-start payload (from a candidate with possibly different
    mesh/size) onto the current mesh of NCells cells (NCells+1 nodes).

    Profiles are interpolated over the NORMALIZED axial position
    zeta = z/L in [0, 1], so they transfer across different N and different
    module lengths. If the source payload already matches the current node
    count, it is returned as-is (no interpolation). Boundary conditions are
    re-enforced after interpolation. Returns a payload dict with the right
    shapes, or None if it cannot be built.
    """
    try:
        FRet = np.asarray(ws["FRet"], dtype=float)
        FPerm = np.asarray(ws["FPerm"], dtype=float)
        PRet = np.asarray(ws["PRet"], dtype=float)
        PPerm = np.asarray(ws["PPerm"], dtype=float)
        T = np.asarray(ws["T"], dtype=float)
    except Exception:
        return None

    n_src = FRet.shape[0]                 # source nodes = N_src + 1
    if FRet.shape[1] != n_comp:
        return None                        # different component count: cannot reuse

    n_tgt = NCells + 1                     # target nodes

    # Exact match: use directly (fast path, unchanged behaviour).
    if n_src == n_tgt:
        payload = {"FRet": FRet.copy(), "FPerm": FPerm.copy(),
                   "PRet": PRet.copy(), "PPerm": PPerm.copy()}
        if T.shape[0] == 2 * n_src:
            payload["T"] = T.copy()
        return payload

    # Source normalized node positions. Use stored zeta if present (adaptive
    # mesh); otherwise assume the source was uniform.
    zeta_src = ws.get("zeta", None)
    if zeta_src is not None and len(zeta_src) == n_src:
        zeta_src = np.asarray(zeta_src, dtype=float)
    else:
        zeta_src = np.linspace(0.0, 1.0, n_src)
    # Target normalized positions: uniform in zeta is fine as an initial
    # guess; the true target mesh only needs a good starting profile.
    zeta_tgt = np.linspace(0.0, 1.0, n_tgt)

    def interp_cols(M):
        """Interpolate every column of M from the source mesh to the target mesh."""
        out = np.empty((n_tgt, M.shape[1]), dtype=float)
        for j in range(M.shape[1]):
            out[:, j] = np.interp(zeta_tgt, zeta_src, M[:, j])
        return out

    FRet_i = interp_cols(FRet)
    FPerm_i = interp_cols(FPerm)
    PRet_i = np.interp(zeta_tgt, zeta_src, PRet)
    PPerm_i = np.interp(zeta_tgt, zeta_src, PPerm)

    # Temperature payload is [T_ret (n_src) | T_per (n_src)]; interpolate
    # each half separately.
    if T.shape[0] == 2 * n_src:
        T_ret = np.interp(zeta_tgt, zeta_src, T[:n_src])
        T_per = np.interp(zeta_tgt, zeta_src, T[n_src:])
        T_i = np.concatenate([T_ret, T_per])
    else:
        T_i = None  # unusable; caller will fall back to cold T guess

    payload = {"FRet": FRet_i, "FPerm": FPerm_i,
               "PRet": PRet_i, "PPerm": PPerm_i}
    # Without a usable T the payload goes WITHOUT the key "T" and the simulator uses the cold temperature guess. Until
    # 04-Oct-2026 a vector of zeros went, which the simulator used as a temperature in kelvin (code review B9;
    # unreachable with the simulator's own payloads, which always carry T with the right shape).
    if T_i is not None:
        payload["T"] = T_i
    return payload
