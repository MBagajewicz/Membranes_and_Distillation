"""Velocity and Reynolds number on both sides, node by node, at the converged state.

Code review of 04-Oct-2026, item A1. The velocity (52)-(53) and Reynolds (45)-(46) constraints of the article existed
in the code only as Set Trimming cuts, evaluated with bounds before the simulation, and the simulated profile was never
checked (measured on the six optima of 30-Sep: the S5 one leaves the bore at 34.7 m/s, against 30). This module computes
the profiles that the enumeration constraint function checks.

THE SAME QUANTITIES AS THE MOMENTUM MODEL

  * free shell area  A_c = pi (D^2 - N d_o^2) / 4 and hydraulic diameter d_h = (D^2 - N d_o^2) / (D + N d_o), with the
    simulator's integer N (those of K_shell in the pressure drop);
  * bore area  A_b = N pi d_i^2 / 4 and diameter d_i (those of K_bore);
  * molar volume  V_m = Z R T / P, with the Z of the pressure drop (the fugacity one, lagged as there; 1 in the ideal
    branch) and the simulator's R;
  * viscosity from the same source as the pressure drop (`fontes_transporte.viscosidade_nos`), at the converged (P, T, x).

Superficial velocity  v = F V_m / A.  Reynolds  Re = (F M / A) d / mu, with M the molar mass of the mixture at the node.
"""
import numpy as np

from .fontes_transporte import viscosidade_nos


def perfis_hidraulicos(sim, props, R, FRet, FPerm, ZRet, ZPerm, PRet, PPerm, T_ret, T_per):
    """Velocity [m/s] and Reynolds profiles on both sides, one value per node.

    The flows are those of ONE tube (the simulator's, before multiplying by `NumberOfTubesInParallel`): velocity and
    Reynolds are local quantities and do not depend on how many tubes run in parallel.

    Contract with the simulator (28-Nov-2026, review of 24-Nov, item 12; list checked on the syntax tree):
    reads `sim.geometry`, `sim.use_fugacity_and_Z`, `sim._Z_ret_last` and `sim._Z_perm_last`. Writes nothing.
    """
    geom = sim.geometry

    def _escalar(x):
        """A scalar from a scalar or a one-element array."""
        # The geometry arrives as a scalar or as a one-element array (the calculation layer passes arrays).
        return float(np.asarray(x, dtype=float).ravel()[0])

    N = _escalar(geom.NFibers)
    d_o = _escalar(geom.DiamFiber_o)
    d_i = _escalar(geom.DiamFiber_i)
    D = _escalar(geom.DiamShell)
    A_casco = np.pi * (D ** 2 - N * d_o ** 2) / 4.0
    d_h = (D ** 2 - N * d_o ** 2) / (D + N * d_o)
    A_bore = N * np.pi * d_i ** 2 / 4.0

    FRet = np.asarray(FRet, dtype=float)
    FPerm = np.asarray(FPerm, dtype=float)
    ZRet = np.asarray(ZRet, dtype=float)
    ZPerm = np.asarray(ZPerm, dtype=float)
    PRet = np.asarray(PRet, dtype=float)
    PPerm = np.asarray(PPerm, dtype=float)
    T_ret = np.asarray(T_ret, dtype=float)
    T_per = np.asarray(T_per, dtype=float)

    usa_Z = bool(sim.use_fugacity_and_Z) and getattr(sim, "_Z_ret_last", None) is not None
    Zc_ret = np.asarray(sim._Z_ret_last, dtype=float) if usa_Z else np.ones_like(FRet)
    Zc_perm = np.asarray(sim._Z_perm_last, dtype=float) if usa_Z else np.ones_like(FPerm)

    mu_ret = viscosidade_nos(sim, props, PRet, T_ret, ZRet)
    mu_perm = viscosidade_nos(sim, props, PPerm, T_per, ZPerm)
    M = np.asarray(props.M, dtype=float)

    v_ret = FRet * Zc_ret * R * T_ret / (PRet * A_casco)
    v_perm = FPerm * Zc_perm * R * T_per / (PPerm * A_bore)
    Re_ret = FRet * (ZRet @ M) * d_h / (A_casco * mu_ret)
    Re_perm = FPerm * (ZPerm @ M) * d_i / (A_bore * mu_perm)
    return {"v_ret": v_ret, "v_perm": v_perm, "Re_ret": Re_ret, "Re_perm": Re_perm}
