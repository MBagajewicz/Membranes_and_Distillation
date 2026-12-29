"""Thermal conductivity of a dilute gas: Wassiljewa mixing rule with the Wilke phi (Mason-Saxena), and Chung for the
pure component without a CoolProp model (16-Oct-2026).

DECISION (author, 02-Oct-2026, `docs/estado/estado_ate_04out.md`): mixture conductivity by Wassiljewa-Mason-Saxena, with
the same phi as the Wilke viscosity, pure components from CoolProp; Chung for the pure component CoolProp does not
model (H2S). The density correction (Stiel-Thodos, proposed) waits for Arge and Miguel and is NOT here: these functions
give the dilute gas. In the transport table the pressure correction still comes from the tabulated CoolProp factor,
where it exists.

    k_mix = sum_i x_i k_i / sum_j x_j phi_ij
    phi_ij = [1 + (mu_i/mu_j)^(1/2) (M_j/M_i)^(1/4)]^2 / [8 (1 + M_i/M_j)]^(1/2)

Chung et al. (1984, 1988), dilute gas:

    k M' / (eta Cv) = 3.75 Psi / (Cv/R)
    Psi = 1 + alpha [0.215 + 0.28288 alpha - 1.061 beta + 0.26665 Z] / [0.6366 + beta Z + 1.061 alpha beta]
    alpha = Cv/R - 3/2,  beta = 0.7862 - 0.7109 omega + 1.3168 omega^2,  Z = 2.0 + 10.5 Tr^2

CONSTANTS TO BE CHECKED against Poling, Prausnitz and O'Connell (5th ed., section 10-3, Chung's method): written from
memory; the Drive PDF has no searchable text and was not opened. Numerical check against CoolProp on the gases it
models, at 303.15 K and 1 bar: Chung errs from -6.8 % (propane) to +2.5 % (CO2); Eucken, from +2.5 % to +8.5 %
(SIMULATOR_CHANGELOG SS3db). The pure viscosity entering Chung is CoolProp's, which has viscosity for H2S.
"""
from functools import lru_cache

import numpy as np

R = 8.31446261815324


def phi_wilke(mu, M):
    """Wilke phi_ij matrix (the same as for the viscosity)."""
    mu = np.asarray(mu, dtype=float)
    M = np.asarray(M, dtype=float)
    num = (1.0 + np.sqrt(mu[:, None] / mu[None, :]) * (M[None, :] / M[:, None]) ** 0.25) ** 2
    den = np.sqrt(8.0 * (1.0 + M[:, None] / M[None, :]))
    return num / den


def wassiljewa_mason_saxena(x, k, mu, M):
    """Conductivity of the dilute mixture [W/(m K)]. Components with x = 0 or a non-finite value are left out."""
    x = np.asarray(x, dtype=float)
    k = np.asarray(k, dtype=float)
    mu = np.asarray(mu, dtype=float)
    M = np.asarray(M, dtype=float)
    good = (x > 0) & np.isfinite(k) & np.isfinite(mu)
    if not np.any(good):
        return float('nan')
    x, k, mu, M = x[good], k[good], mu[good], M[good]
    phi = phi_wilke(mu, M)
    return float(np.sum(x * k / (phi @ x)))


def chung(T, M, Tc, omega, cv_molar, eta):
    """Conductivity of the dilute pure gas by Chung [W/(m K)]. M in kg/mol, cv in J/(mol K), eta in Pa s."""
    alpha = cv_molar / R - 1.5
    beta = 0.7862 - 0.7109 * omega + 1.3168 * omega ** 2
    Z = 2.0 + 10.5 * (T / Tc) ** 2
    psi = 1.0 + alpha * ((0.215 + 0.28288 * alpha - 1.061 * beta + 0.26665 * Z)
                         / (0.6366 + beta * Z + 1.061 * alpha * beta))
    return 3.75 * psi * eta * R / M


@lru_cache(maxsize=4096)
def dilute_pure(name, T):
    """(k, mu) of the pure component at T and 1 bar: CoolProp; k by Chung when CoolProp has no conductivity model."""
    import CoolProp.CoolProp as CP
    T = float(T)
    mu = CP.PropsSI('V', 'T', T, 'P', 1e5, name)
    try:
        k = CP.PropsSI('L', 'T', T, 'P', 1e5, name)
    except Exception:
        k = chung_from_coolprop(name, T, mu)
    return float(k), float(mu)


def chung_from_coolprop(name, T, eta=None):
    """Chung with Tc, omega, M and ideal-gas Cv (and the viscosity, if not given) from CoolProp."""
    import CoolProp.CoolProp as CP
    M = CP.PropsSI('M', name)
    Tc = CP.PropsSI('Tcrit', name)
    omega = CP.PropsSI('acentric', name)
    cv = CP.PropsSI('CP0MOLAR', 'T', T, 'P', 1e5, name) - R
    if eta is None:
        eta = CP.PropsSI('V', 'T', T, 'P', 1e5, name)
    return chung(T, M, Tc, omega, cv, eta)
