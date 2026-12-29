#region Title: mixture_viscosity
# Nature: Gas-mixture viscosity, dilute + residual
# Methodology: Chapman-Enskog (first approximation) with the interactions of Bzowski et al. (1990) + one-fluid
#              corresponding states with methane as reference
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#  0.0       01-Oct-2026    João Tupinambá                 Proposed as the reference of the transport table, in place
#                                                          of the CoolProp mixture viscosity. SS3ce
##################################################################################################################
#endregion
"""Gas-mixture viscosity, the reference for the transport table.

WHY THIS EXISTS

The transport table (`transport_properties.py`) used to be built against the CoolProp mixture viscosity. That is not a mixing
model: it is

    eta_mix = exp( sum_i x_i ln eta_i(rho_mix, T) )

the geometric mean of the PURE viscosities evaluated at the molar density of the mixture (checked bit for bit on
01-Oct-2026), and CoolProp itself flags it as "Mixture model for viscosity is highly approximate". Two defects,
measured (SS3ce):

  * in the dilute gas, the permeate regime (1 to 3 bar, where the deciding pressure drop is), the geometric mean is 2 to
    5% below kinetic theory for CO2-CH4;
  * in the retentate, propane, n-butane and H2S are evaluated at the mixture density, which for them falls inside the
    saturation curve: the pure value is that of a state that does not exist (in S3 at 283 K the H2S one comes out
    negative and the mixture becomes NaN).

WHAT THIS MODULE COMPUTES

    eta(T, rho, x) = eta0(T, x) + eta_r(T, rho, x)

eta0, dilute gas. Chapman-Enskog theory for mixtures, first approximation (Hirschfelder, Curtiss & Bird, 1954, ch. 8):

    eta0 = x' H^-1 x
    H_ii = x_i^2/eta_i + sum_{k!=i} 2 x_i x_k/eta_ik * M_i M_k/(M_i+M_k)^2 * (5/(3A*_ik) + M_k/M_i)
    H_ij = -2 x_i x_j/eta_ij * M_i M_j/(M_i+M_j)^2 * (5/(3A*_ij) - 1)

  * eta_i, the pure component: dilute term of the fluid's own reference correlation in CoolProp
    (`viscosity_contributions()['dilute']`);
  * eta_ij and A*_ij, the interaction: corresponding-states principle of Bzowski, Kestin, Mason & Uribe, J. Phys.
    Chem. Ref. Data 19, 1179 (1990): sigma_ij and eps_ij from Table A3 and the functionals Omega(2,2)* and Omega(1,1)*
    of the molecular gases, Eqs. (B1a) and (B2a), with A* = Omega(2,2)*/Omega(1,1)*. Covers the pairs among N2, CO2,
    CH4 and C2H6. The authors estimate about 1% on the mixture viscosity;
  * pairs with propane, n-butane or H2S, not in Table A3: Lennard-Jones, with sigma and eps of each pure component
    FITTED to the CoolProp dilute viscosity between 230 and 340 K, Lorentz-Berthelot rule and the collision integrals
    of Neufeld, Janzen & Aziz, J. Chem. Phys. 57, 1100 (1972).

Checked (tools/viscosidade_conferencia.py): the interaction scheme reproduces Table 10 of Bzowski et al. (equimolar
N2-C2H6, 250 to 333 K) within -0.05 to -0.12% with the scheme's own pure components, and within -0.08 to +0.38% with
the CoolProp pure components, which this module uses. Against Kestin's data for N2-CO2 at 293 and 303 K (via Brokaw,
NASA TN D-4496, Table I), with the measured pure components, it errs between -0.14 and -0.54%; on the same data Wilke
errs up to -2.2%, Herning-Zipperer up to -2.0% and the CoolProp geometric mean up to -1.5%.

eta_r, residual (density) part. One-fluid corresponding states in the spirit of Ely & Hanley, Ind. Eng. Chem. Fundam.
20, 323 (1981), with METHANE as reference fluid (CoolProp reference correlation), shape factors equal to 1 and
one-fluid van der Waals rules:

    f_i = Tc_i/Tc_0      h_i = rhoc_0/rhoc_i
    h_x = sum x_i x_j h_ij,   h_ij = (h_i^(1/3) + h_j^(1/3))^3 / 8
    f_x h_x = sum x_i x_j f_ij h_ij,   f_ij = (f_i f_j)^(1/2)
    eta_r = F * eta_r,0(rho h_x, T/f_x),   F = (M_x/M_0)^(1/2) f_x^(1/2) h_x^(-2/3)

with M_x by the Ely and Hanley mass rule (the form used here: see `_ely_hanley_mass`; TO BE CHECKED IN THE SOURCE
before citing it in the article). Measured against the pure reference correlations at the scenario conditions: exact
for methane, which dominates the mixtures; -0.3 to +1.2% of the total for CO2 up to 40 bar; +0.4 to +1.2% for N2 up to
100 bar; -1.5 to -4.7% for ethane. The density comes from the caller (the table uses the HEOS one of the mixture, which
it already computes).

COST

Called only when the table is BUILT, once per scenario: the per-candidate cost of the enumeration does not change.
Caches per component and per temperature keep the build time in the same order as before.
"""
from typing import Dict, Sequence, Tuple

import numpy as np

# --------------------------------------------------------------------------------------------------------------
# Bzowski, Kestin, Mason & Uribe (1990), Table A3: effective spherical sigma_ij (nm) and eps_ij/k (K).
# Only the pairs among the four project gases that the table covers.
# --------------------------------------------------------------------------------------------------------------
_BZ_NAME = {'Nitrogen': 'N2', 'CarbonDioxide': 'CO2', 'Methane': 'CH4', 'Ethane': 'C2H6'}
_SIGMA = {('N2', 'N2'): 0.3652, ('CO2', 'CO2'): 0.3769, ('CH4', 'CH4'): 0.3721, ('C2H6', 'C2H6'): 0.4371,
          ('N2', 'CO2'): 0.3711, ('N2', 'CH4'): 0.3687, ('N2', 'C2H6'): 0.4032,
          ('CO2', 'CH4'): 0.3745, ('CO2', 'C2H6'): 0.4074, ('CH4', 'C2H6'): 0.4057}
_EPS = {('N2', 'N2'): 98.4, ('CO2', 'CO2'): 245.3, ('CH4', 'CH4'): 161.4, ('C2H6', 'C2H6'): 241.9,
        ('N2', 'CO2'): 155.0, ('N2', 'CH4'): 125.0, ('N2', 'C2H6'): 146.8,
        ('CO2', 'CH4'): 198.5, ('CO2', 'C2H6'): 238.9, ('CH4', 'C2H6'): 192.5}

# Aliases used in the scenarios -> CoolProp names (the same as transport_properties.ALIASES)
_ALIASES = {'CO2': 'CarbonDioxide', 'CH4': 'Methane', 'N2': 'Nitrogen',
             'H2S': 'HydrogenSulfide', 'C2H6': 'Ethane', 'C3H8': 'Propane'}

_REFERENCE = 'Methane'


def canonical(name: str) -> str:
    """CoolProp name of a component alias."""
    return _ALIASES.get(name, name)


def _par(a, b, table):
    """Value of the pair (a, b) in a table keyed by unordered pairs, or None."""
    v = table.get((a, b))
    return table.get((b, a)) if v is None else v


# --------------------------------------------------------------------------------------------------------------
# Collision functionals
# --------------------------------------------------------------------------------------------------------------
def omega22_bzowski(Ts):
    """Bzowski et al. (1990), Eq. (B1a), molecular gases, 1 <= T* <= 10."""
    lt = np.log(Ts)
    return np.exp(0.46641 - 0.56991 * lt + 0.19591 * lt ** 2 - 0.03879 * lt ** 3 + 0.00259 * lt ** 4)


def omega11_bzowski(Ts):
    """Bzowski et al. (1990), Eq. (B2a), molecular gases, 1 <= T* <= 10."""
    lt = np.log(Ts)
    return np.exp(0.295402 - 0.510069 * lt + 0.189395 * lt ** 2 - 0.045427 * lt ** 3 + 0.0037928 * lt ** 4)


def omega22_lj(Ts):
    """Lennard-Jones (12-6), Neufeld, Janzen & Aziz (1972)."""
    return 1.16145 * Ts ** -0.14874 + 0.52487 * np.exp(-0.77320 * Ts) + 2.16178 * np.exp(-2.43787 * Ts)


def omega11_lj(Ts):
    """Lennard-Jones (12-6), Neufeld, Janzen & Aziz (1972)."""
    return (1.06036 * Ts ** -0.15610 + 0.19300 * np.exp(-0.47635 * Ts)
            + 1.03587 * np.exp(-1.52996 * Ts) + 1.76474 * np.exp(-3.89411 * Ts))


def _eta_ce(M_red2, T, sigma_nm, omega22):
    """Chapman-Enskog viscosity, first approximation [Pa.s]: 26,693 sqrt(M T)/(sigma^2 Omega) micropoise,
    sigma in angstrom. For the interaction, M -> 2 Mi Mj/(Mi + Mj)."""
    return 26.693e-7 * np.sqrt(M_red2 * T) / ((10.0 * sigma_nm) ** 2 * omega22)


# --------------------------------------------------------------------------------------------------------------
# Pure-component properties, cached
# --------------------------------------------------------------------------------------------------------------
_STATES: Dict[str, object] = {}
_DILUTE: Dict[Tuple[str, float], float] = {}
_LJ: Dict[str, Tuple[float, float]] = {}
_CRIT: Dict[str, Tuple[float, float, float]] = {}


def _state(name):
    """Cached CoolProp state of a pure component."""
    import CoolProp.CoolProp as CP
    n = canonical(name)
    if n not in _STATES:
        _STATES[n] = CP.AbstractState('HEOS', n)
    return _STATES[n]


def pure_dilute_viscosity(name: str, T: float) -> float:
    """Dilute term of the pure component's reference correlation in CoolProp [Pa.s]."""
    import CoolProp
    key = (canonical(name), round(float(T), 9))
    v = _DILUTE.get(key)
    if v is None:
        s = _state(name)
        s.update(CoolProp.DmolarT_INPUTS, 1e-3, float(T))
        v = float(s.viscosity_contributions()['dilute'])
        _DILUTE[key] = v
    return v


def critical(name: str) -> Tuple[float, float, float]:
    """(Tc [K], rhoc [mol/m3], M [kg/mol]) from CoolProp."""
    import CoolProp.CoolProp as CP
    n = canonical(name)
    if n not in _CRIT:
        _CRIT[n] = (CP.PropsSI('Tcrit', n), CP.PropsSI('rhomolar_critical', n), CP.PropsSI('M', n))
    return _CRIT[n]


def lennard_jones(name: str) -> Tuple[float, float]:
    """Lennard-Jones sigma (nm) and eps/k (K) FITTED to the CoolProp dilute viscosity of the pure component, 230 to
    340 K, with the Omega(2,2)* of Neufeld et al. Only for the pairs that Table A3 of Bzowski does not cover."""
    n = canonical(name)
    if n not in _LJ:
        from scipy.optimize import least_squares
        Ts = np.linspace(230.0, 340.0, 12)
        ref = np.array([pure_dilute_viscosity(n, T) for T in Ts])
        M = critical(n)[2] * 1e3

        def res(p):
            """Residual of the Lennard-Jones fit at parameters p."""
            return np.log(_eta_ce(M, Ts, p[0], omega22_lj(Ts / p[1]))) - np.log(ref)

        sol = least_squares(res, [0.4, 200.0], bounds=([0.2, 20.0], [0.8, 1000.0]))
        _LJ[n] = (float(sol.x[0]), float(sol.x[1]))
    return _LJ[n]


# --------------------------------------------------------------------------------------------------------------
# Dilute gas
# --------------------------------------------------------------------------------------------------------------
def _interactions(var_names: Sequence[str], T: float):
    """eta_ij and A*_ij of every pair at temperature T (Bzowski table or fitted Lennard-Jones)."""
    n = len(var_names)
    M = np.array([critical(c)[2] * 1e3 for c in var_names])          # g/mol
    E = np.zeros((n, n))
    A = np.ones((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            a, b = _BZ_NAME.get(canonical(var_names[i])), _BZ_NAME.get(canonical(var_names[j]))
            if a and b:
                s, e = _par(a, b, _SIGMA), _par(a, b, _EPS)
                Ts = T / e
                o22, o11 = omega22_bzowski(Ts), omega11_bzowski(Ts)
            else:
                si, ei = lennard_jones(var_names[i])
                sj, ej = lennard_jones(var_names[j])
                s, e = 0.5 * (si + sj), np.sqrt(ei * ej)
                Ts = T / e
                o22, o11 = omega22_lj(Ts), omega11_lj(Ts)
            E[i, j] = E[j, i] = _eta_ce(2 * M[i] * M[j] / (M[i] + M[j]), T, s, o22)
            A[i, j] = A[j, i] = o22 / o11
    return M, E, A


def dilute_viscosity(var_names: Sequence[str], x, T: float) -> float:
    """Chapman-Enskog for the mixture, first approximation [Pa.s]. Components with x = 0 are left out (the matrix
    would be singular, and they do not contribute)."""
    x = np.asarray(x, dtype=float)
    alive = x > 0
    if not np.any(alive):
        raise ValueError("zero composition")
    var_names = [c for c, v in zip(var_names, alive) if v]
    x = x[alive] / x[alive].sum()
    eta = np.array([pure_dilute_viscosity(c, T) for c in var_names])
    if len(var_names) == 1:
        return float(eta[0])
    M, E, A = _interactions(var_names, float(T))
    n = len(x)
    H = np.zeros((n, n))
    for i in range(n):
        H[i, i] = x[i] ** 2 / eta[i]
        for k in range(n):
            if k == i:
                continue
            mm = M[i] * M[k] / (M[i] + M[k]) ** 2
            H[i, i] += 2 * x[i] * x[k] / E[i, k] * mm * (5.0 / (3.0 * A[i, k]) + M[k] / M[i])
            H[i, k] = -2 * x[i] * x[k] / E[i, k] * mm * (5.0 / (3.0 * A[i, k]) - 1.0)
    return float(x @ np.linalg.solve(H, x))


# --------------------------------------------------------------------------------------------------------------
# Parte residual
# --------------------------------------------------------------------------------------------------------------
def _ely_hanley_mass(x, M, fij, hij, fx, hx):
    """M_x = [sum x_i x_j M_ij^(1/2) f_ij^(1/2) h_ij^(4/3)]^2 / (f_x h_x^(8/3)), M_ij = 2 M_i M_j/(M_i+M_j).
    Reduces to M_i for a pure component. TO BE CHECKED IN THE SOURCE (Ely & Hanley 1981) before citing in the article."""
    Mij = 2 * M[:, None] * M[None, :] / (M[:, None] + M[None, :])
    return (x @ (np.sqrt(Mij * fij) * hij ** (4.0 / 3.0)) @ x) ** 2 / (fx * hx ** (8.0 / 3.0))


def residual_viscosity(var_names: Sequence[str], x, T: float, rho: float) -> float:
    """eta - eta_dilute, by one-fluid corresponding states with methane as reference [Pa.s]."""
    import CoolProp
    x = np.asarray(x, dtype=float)
    x = x / x.sum()
    Tc0, rc0, M0 = critical(_REFERENCE)
    f = np.array([critical(c)[0] / Tc0 for c in var_names])
    h = np.array([rc0 / critical(c)[1] for c in var_names])
    M = np.array([critical(c)[2] for c in var_names])
    hij = (h[:, None] ** (1.0 / 3.0) + h[None, :] ** (1.0 / 3.0)) ** 3 / 8.0
    fij = np.sqrt(f[:, None] * f[None, :])
    hx = float(x @ hij @ x)
    fx = float(x @ (fij * hij) @ x) / hx
    Mx = _ely_hanley_mass(x, M, fij, hij, fx, hx)
    F = np.sqrt(Mx / M0) * np.sqrt(fx) * hx ** (-2.0 / 3.0)
    s = _state(_REFERENCE)
    s.update(CoolProp.DmolarT_INPUTS, float(rho) * hx, float(T) / fx)
    return float(F * (s.viscosity() - s.viscosity_contributions()['dilute']))


def mix_viscosity(var_names: Sequence[str], x, T: float, rho: float) -> Tuple[float, float, float]:
    """(eta, eta_dilute, eta_residual) [Pa.s] for composition x, temperature T [K] and molar density of the mixture
    rho [mol/m3]."""
    d = dilute_viscosity(var_names, x, T)
    r = residual_viscosity(var_names, x, T, rho)
    return d + r, d, r
