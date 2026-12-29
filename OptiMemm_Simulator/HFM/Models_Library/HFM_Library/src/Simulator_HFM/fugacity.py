"""Fugacities of the outer loop, with the phi refresh cadence.

Moved out of `Simulator_Run_HFM` in the mechanical split of 10-Sep-2026 (step 2), same bodies, `self` -> `sim`.
`fugacities` is the gate (pay for the CoolProp flash or reuse the stored phi) and `get_fugacities` is the flash itself.
Both keep state on the simulator; each docstring lists it. The class still exposes `_get_fugacities` and `_fugacities`.
"""
from typing import Tuple

import numpy as np

from Common.PhysicalProperties.CoolProp.Mix_Properties_CoolProp_HEOS import MixPropertiesCoolPropHEOS


def fugacities(sim, components, PRetCell, PPermCell, T_guess, ZRet, ZPerm, NCells):
    """Fugacities for the outer loop with a phi-refresh cadence.

    The fugacity coefficient phi is a WEAK (slowly composition-varying)
    quantity; the composition x it multiplies is the STRONG coupling. So phi
    is recomputed from CoolProp only every `phi_refresh_every` calls; in
    between, the cached phi is applied to the CURRENT composition and
    pressure (f = phi * x * P). This keeps the strong coupling live every
    iteration (no convergence penalty) while skipping the expensive CoolProp
    flash most of the time. phi_refresh_every = 1 recomputes every call
    (exact previous behaviour).

    Contract with the simulator (28-Nov-2026, review of 24-Nov, item 12; list checked on the syntax tree):
    reads `sim.phi_refresh_every`, `sim._fug_call_count` and the stored phi (`sim._phi_ret`, `sim._phi_perm`); calls
    `sim._get_fugacities`. Writes `sim._fug_call_count` (the phi cadence), `sim._phi_ret` and `sim._phi_perm` (phi of
    the last refresh, read again here and by `_configure_second_order`, `_sealed_tip`, `_final_gate` and
    `_sanitize_phi`) and `sim._Z_ret_last`, `sim._Z_perm_last` (read by `update_pressures` and `hydraulic_profiles`).
    """
    K = int(getattr(sim, "phi_refresh_every", 1))
    cnt = getattr(sim, "_fug_call_count", 0)
    sim._fug_call_count = cnt + 1
    ZR = np.asarray(ZRet, dtype=float)
    ZP = np.asarray(ZPerm, dtype=float)
    PR = np.asarray(PRetCell, dtype=float)[:, None]
    PP = np.asarray(PPermCell, dtype=float)[:, None]
    if K <= 1 or (cnt % K == 0) or getattr(sim, "_phi_ret", None) is None:
        fug_ret, fug_perm, Z_ret, Z_perm = sim._get_fugacities(
            components, PRetCell, PPermCell, T_guess, ZRet, ZPerm, NCells)
        phi_ret = fug_ret / np.maximum(ZR * PR, 1e-300)
        phi_perm = fug_perm / np.maximum(ZP * PP, 1e-300)
        phi_ret, phi_perm, fug_ret, fug_perm = _sanitize_phi(
            sim, phi_ret, phi_perm, ZR, PR, ZP, PP, fug_ret, fug_perm)
        sim._phi_ret = phi_ret
        sim._phi_perm = phi_perm
        sim._Z_ret_last = Z_ret        # for the (lagged) pressure drop
        sim._Z_perm_last = Z_perm
        return fug_ret, fug_perm
    # Cheap path: reuse cached phi (and cached Z) against the current state.
    return sim._phi_ret * ZR * PR, sim._phi_perm * ZP * PP


# ---------------------------------------------------------------------------
# Sanitizing the fugacity coefficient
# ---------------------------------------------------------------------------
# phi is dimensionless and of known order (about 0.1 to 2 for these mixtures and pressures). The admitted range, 1e-6
# to 1e3, is deliberately wide: anything outside it is a failure of the property library, not physics. On 17-Sep-2026
# CoolProp returned phi = 3.19e+289 at a normal state of an S3 narrow-bore candidate, and the linear solve propagated it
# faithfully (it is linear in FMemb). Only the bad entries are replaced, by the phi of the previous refresh when it has
# the same shape, else by 1.0 (ideal gas); `sim._phi_sanitized` counts them. SS3bk
_PHI_MIN = 1e-6
_PHI_MAX = 1e3


def _sanitize_phi(sim, phi_ret, phi_perm, ZR, PR, ZP, PP, fug_ret, fug_perm):
    """Replace phi outside [_PHI_MIN, _PHI_MAX] (or not finite) by the phi of the previous refresh, or 1.

    Contract with the simulator (28-Nov-2026, review of 24-Nov, item 12): reads `sim._phi_ret` and `sim._phi_perm`;
    writes `sim._phi_sanitized`, the cumulative number of replaced coefficients. Nothing reads that counter today.
    """
    mau_r = (~np.isfinite(phi_ret)) | (phi_ret < _PHI_MIN) | (phi_ret > _PHI_MAX)
    mau_p = (~np.isfinite(phi_perm)) | (phi_perm < _PHI_MIN) | (phi_perm > _PHI_MAX)
    n = int(mau_r.sum()) + int(mau_p.sum())
    if n == 0:
        # Nothing to repair: return the ORIGINAL CoolProp fugacities, not phi*Z*P; the round trip f -> phi -> f would
        # add rounding and break the bit-for-bit neutrality of the guard.
        return phi_ret, phi_perm, fug_ret, fug_perm
    prev_r = getattr(sim, "_phi_ret", None)
    prev_p = getattr(sim, "_phi_perm", None)
    rec_r = prev_r if (prev_r is not None and np.shape(prev_r) == np.shape(phi_ret)) else 1.0
    rec_p = prev_p if (prev_p is not None and np.shape(prev_p) == np.shape(phi_perm)) else 1.0
    phi_ret = np.where(mau_r, rec_r, phi_ret)
    phi_perm = np.where(mau_p, rec_p, phi_perm)
    sim._phi_sanitized = getattr(sim, "_phi_sanitized", 0) + n
    return phi_ret, phi_perm, phi_ret * ZR * PR, phi_perm * ZP * PP


def get_fugacities(sim, components: list, PRetCell: np.ndarray, PPermCell: np.ndarray,
                   T_guess: np.ndarray, ZRet: np.ndarray, ZPerm: np.ndarray, NCells: int) -> Tuple[np.ndarray, np.ndarray]:
    """
    Calculates fugacity arrays for retentate and permeate streams.
    Returns: (fug_ret_array, fug_perm_array)

    Contract with the simulator (28-Nov-2026, review of 24-Nov, item 12; list checked on the syntax tree):
    reads `sim.eospackage` and the stored objects `sim._prop_ret_cache`, `sim._prop_perm_cache`; writes these two
    objects (reused in the next call). Nothing else reads them.
    """
    # Reuse the CoolProp property objects across the outer/fugacity
    # iterations of this candidate instead of rebuilding the NStates
    # AbstractState objects every call (the dominant cost). set_conditions()
    # updates P/T/Z in place; the objects are rebuilt only if the node count
    # changes (adaptive mesh) or the component set differs.
    Tret = T_guess[:NCells + 1]
    Tperm = T_guess[NCells + 1:]
    prop_ret = getattr(sim, "_prop_ret_cache", None)
    prop_perm = getattr(sim, "_prop_perm_cache", None)
    if (prop_ret is None or prop_ret.NStates != NCells + 1
            or list(prop_ret.components) != list(components)):
        prop_ret = MixPropertiesCoolPropHEOS(
            components=components, P=PRetCell, T=Tret, Z=ZRet,
            force_gas_phase=True, eos=sim.eospackage)
        prop_perm = MixPropertiesCoolPropHEOS(
            components=components, P=PPermCell, T=Tperm, Z=ZPerm,
            force_gas_phase=True, eos=sim.eospackage)
        sim._prop_ret_cache = prop_ret
        sim._prop_perm_cache = prop_perm
    else:
        prop_ret.set_conditions(P=PRetCell, T=Tret, Z=ZRet)
        prop_perm.set_conditions(P=PPermCell, T=Tperm, Z=ZPerm)

    prop_ret.update_all()
    prop_perm.update_all()

    fug_ret_array = np.array([state["components"]["fugacity"] for state in prop_ret.props])
    fug_perm_array = np.array([state["components"]["fugacity"] for state in prop_perm.props])
    # Real-gas compressibility Z per node -- free from the states already
    # flashed for the fugacity; consumed by the pressure drop when
    # use_fugacity_and_Z is on.
    Z_ret = np.array([st.compressibility_factor() for st in prop_ret.states])
    Z_perm = np.array([st.compressibility_factor() for st in prop_perm.states])
    return fug_ret_array, fug_perm_array, Z_ret, Z_perm
