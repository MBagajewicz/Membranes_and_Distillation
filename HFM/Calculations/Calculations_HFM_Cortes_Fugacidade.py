"""
Calculations_HFM_Cortes_Fugacidade.py -- the two area cuts of Set Trimming certified for the fugacity flux law.

15-Nov-2026. Theory, numbers and the audit that motivated it: docs/Auditoria_Cortes_Area_Gas_Real_15nov.docx
(sections 3 and 4) and tools/auditoria_cortes_gas_real_15nov/.

WHY
---
With UseFugacity = True the simulator uses J_i = Q_i (phi_R,i P_R x_i - phi_P,i P_P y_i). The area floor
(Calculations_HFM_Min_Area_XR_Comp) and the loss ceiling (Calculations_HFM_Max_Area_Loss) were derived for partial
pressures (phi = 1):
  * ceiling: the derivation needs a LOWER bound of the flux of the constrained component m, and phi_R,m < 1 (0.74 to
    0.86 for CH4 in S0-S5) makes the real flux smaller. The ideal ceiling is too small: unsafe direction.
  * floor: the ideal proof needs every flux at most the ideal one (N2 has phi up to 1.33) and a pointwise ordering
    that fails for components the real gas retains more (heavy hydrocarbons). A synthetic module meeting the seven
    hypotheses of the floor docstring reaches Theta 3.7 % below the ideal floor.

WHAT IS CERTIFIED
-----------------
Both statements hold for one module and for any chain of closed-end modules in series along the retentate, each
stage a bank of identical modules in parallel, with nothing entering the retentate (no sweep, no recycle).

Floor (Theorem P). With kappa_i = Q_i phimax_i, phimax_i >= phi_R,i on every retentate state, and P_R <= P_F:
    every chain that delivers x_k <= Theta has total area A >= A_F = (1/P_F) sum_i F_i0 (1 - exp(-kappa_i s_F))/kappa_i,
    s_F = ln(1/u*)/kappa_k, u* the root in (0, 1) of u = c (sum over certified pairs j of x_j0 u**(Q_j/Q_k) + sum over
    the other j != k of x_j0), c = Theta / ((1 - Theta) x_k0).
  The key k is chosen by the caller (fastest_retentate_key, as for the ideal floor); the floor is valid for any
  key. A pair (k, v) is certified when conditions C1-C3 of Theorem F (docs/Spec_Consistency_Rotas_29out.docx, section 2)
  hold on the sampled box; then u_v <= u_k**(Q_v/Q_k). Every other component enters with u_j <= 1, which needs no
  hypothesis. The key does not need to be the fastest species.

Ceiling (Theorem T). With P_R >= P_R,min, P_P <= P_P,max, phi_R,m >= phiR_min and phi_P,m <= phiP_max:
    a = Q_m phiR_min P_R,min / F, b = Q_m phiP_max P_P,max; every chain with A > A_UB loses more than Psi of m,
    A_UB = -(1/a) ln(((1 - Psi) F_m0 - b/a) / (F_m0 - b/a)).

WHERE THE PHI BOUNDS COME FROM (measured, not proved)
----------------------------------------------------
The box of tools/spec_consistency_29out/gasreal_cenarios.py, with the scenario EOS (CoolProp): retentate pressures
P_Feed - MAX_DP_RET to P_Feed, temperatures T - 60 to T + 10 K, compositions along the Rayleigh path; permeate
pressures P_Permeate to MAX_P_PERM. The bounds are widened by MARGEM_PHI on the safe side. If the box cannot be
evaluated, the cut does nothing (floor 0, ceiling inf).

FIXED LIMITS (26-Dec-2026, decision D4, task 9)
-----------------------------------------------
A sample of about 90 states is a measurement, not a proof, so since 26-Dec-2026 each bound is the WIDER of the sampled
value and a fixed limit with a physical argument (author: "precisamos fazer coisas simples"):
  * phimax on the retentate: PHI_RET_MAX = 1 for every component but N2, PHI_RET_MAX_N2 = 1.5 (below the Boyle
    temperature the fugacity coefficient of a gas is below 1; N2 is the exception in these mixtures, sampled up to
    1.31 in HEOS);
  * phiR_min of the valuable component (CH4) on the retentate: PHI_RET_MIN_VALIOSO = 0.6 (sampled down to 0.77 in HEOS);
  * phiP_max of the valuable component on the permeate: PHI_PERM_MAX_VALIOSO = 1.05 (permeate below 10 bar).
The certified pair key-valuable of Theorem P (C1-C3 of Theorem F, checked on the same sampled box) is no longer used,
so the floor takes u_j <= 1 for every j != k; with D2 it would remove 0 to 3.7 % of the candidates that reach the
enumeration (measured 26-Dec-2026, changelog SS3fn).
Changelog SS3fl.

WITHOUT FUGACITY
----------------
With UseFugacity = False the original ideal-gas cuts are proved and are returned unchanged.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

MARGEM_PHI = 0.02          # bounds widened by 2 % on the safe side (phimax up, phiR_min down, phiP_max up)
PHI_RET_MAX = 1.0          # fixed ceiling of phi on the retentate, every component but N2 (D4, 26-Dec-2026)
PHI_RET_MAX_N2 = 1.5       # fixed ceiling of phi of N2 on the retentate
PHI_RET_MIN_VALIOSO = 0.6  # fixed floor of phi of the valuable component on the retentate
PHI_PERM_MAX_VALIOSO = 1.05  # fixed ceiling of phi of the valuable component on the permeate
_CACHE = {}


def _phis(st, x, P, T):
    import CoolProp
    from CoolProp.CoolProp import PT_INPUTS
    st.set_mole_fractions(list(x))
    st.specify_phase(CoolProp.iphase_gas)
    st.update(PT_INPUTS, float(P), float(T))
    return np.array([st.fugacity_coefficient(i) for i in range(len(x))])


def caixa_fugacidade(m_p, Q, k, theta, n=5):
    """Fugacity coefficients on the sampled box (same box as tools/spec_consistency_29out/gasreal_cenarios.py).
    Returns (phi on retentate states, phi on permeate states), arrays (n_states, n_comp)."""
    from CoolProp.CoolProp import AbstractState
    comps = list(m_p['COMPONENTS'])
    x0 = np.asarray(m_p['comp_f'], float)
    st = AbstractState(m_p.get('EOS', 'PR'), '&'.join(comps))
    r = Q / Q[k]
    ret, per = [x0], []
    for u in np.geomspace(1e-6, 1.0, 14):
        F = x0 * u ** r
        x = F / F.sum()
        if x[k] >= 0.5 * theta:
            ret.append(x)
            if u < 1.0:
                ac = x0 - F
                per.append(ac / ac.sum())
    for x in ret:
        w = Q * x / np.sum(Q * x)
        for t in (0.0, 0.5, 1.0):
            per.append((1 - t) * x + t * w)
    T = float(m_p['T'])
    PF, Pp = float(m_p['P_Feed']), float(m_p['P_Permeate'])
    PR = np.linspace(PF - float(m_p['MAX_DP_RET']), PF, n)
    PP = np.linspace(Pp, float(m_p['MAX_P_PERM']), n)
    TT = np.linspace(T - 60.0, T + 10.0, n)
    fR, fP = [], []
    for lista, Ps, out in ((ret, PR, fR), (per, PP, fP)):
        for x in lista:
            x = np.maximum(x, 1e-12)
            x = x / x.sum()
            for P in Ps:
                for t in TT:
                    try:
                        out.append(_phis(st, x, P, t))
                    except Exception:                         # noqa: BLE001  (state outside the EOS gas phase)
                        pass
    return np.array(fR), np.array(fP)


def _assinatura(m_p, material):
    Q = m_p['Q'][material] if isinstance(m_p['Q'], dict) else m_p['Q']
    campos = ('COMPONENTS', 'comp_f', 'P_Feed', 'P_Permeate', 'MAX_DP_RET', 'MAX_P_PERM', 'T', 'EOS', 'f_total',
              'MAX_LOSS_PERM', 'MAX_COMP_RET', 'KEY_COMPONENT_COMP_RET', 'KEY_COMPONENT_RECOVERY_PERM')
    return repr((material, tuple(np.asarray(Q, float)), tuple(repr(m_p.get(c)) for c in campos)))


def cotas_fugacidade(m_p, material, k, theta):
    """phi bounds for one material and key k (index) with limit theta, cached per scenario: dict with phimax (per component, retentate), phiRv_min,
    phiPv_max (valuable component), par_ok (C1-C3 of Theorem F for the pair key-valuable), k, v, theta."""
    chave = _assinatura(m_p, material) + repr((int(k), float(theta)))
    if chave in _CACHE:
        return _CACHE[chave]
    comps = list(m_p['COMPONENTS'])
    Q = np.asarray(m_p['Q'][material] if isinstance(m_p['Q'], dict) else m_p['Q'], float)
    v = comps.index(m_p['KEY_COMPONENT_RECOVERY_PERM'])
    try:
        fR, fP = caixa_fugacidade(m_p, Q, k, theta)
    except Exception:                                             # noqa: BLE001
        fR, fP = np.empty((0, len(comps))), np.empty((0, len(comps)))
    out = dict(k=k, v=v, theta=theta, ok=len(fR) > 0 and len(fP) > 0)
    if out['ok']:
        # D4 (26-Dec-2026): the wider of the sampled bound and the fixed limit (module docstring, FIXED LIMITS).
        fixo = np.array([PHI_RET_MAX_N2 if c in ('N2', 'Nitrogen') else PHI_RET_MAX for c in comps])
        out['phimax'] = np.maximum(fR.max(0) * (1.0 + MARGEM_PHI), fixo)
        out['phiRv_min'] = min(fR[:, v].min() * (1.0 - MARGEM_PHI), PHI_RET_MIN_VALIOSO)
        out['phiPv_max'] = max(1.0, fP[:, v].max() * (1.0 + MARGEM_PHI), PHI_PERM_MAX_VALIOSO)
        # Theorem F, conditions C1-C3 for the pair (k, v), as in gasreal_cenarios.py. Informative since 26-Dec-2026:
        # piso_area no longer uses the pair (D4).
        x0 = np.asarray(m_p['comp_f'], float)
        a = Q[k] / Q[v]
        rR = fR[:, k] / fR[:, v]
        rP = fP[:, k] / fP[:, v]
        rho_max = float(m_p['MAX_P_PERM']) / (float(m_p['P_Feed']) - float(m_p['MAX_DP_RET']))
        sig = fP[:, v].max() / fR[:, v].min()
        lam = rho_max * sig / ((1.0 - float(m_p['MAX_LOSS_PERM'])) * x0[v])
        out['par_ok'] = bool(rR.max() <= 1.0 and rR.max() <= rP.min() and a * rR.min() - 1.0 > lam * (a * rP.max() - 1.0))
    _CACHE[chave] = out
    return out


def piso_certificado(Q, x0, F, PF, theta, k, phimax, pares_certificados=()):
    """Theorem P: certified area floor [m2]. pares_certificados: components j with u_j <= u_k**(Q_j/Q_k) proved."""
    Q = np.asarray(Q, float)
    x0 = np.asarray(x0, float)
    kap = Q * np.asarray(phimax, float)
    cert = set(pares_certificados)
    c = theta / ((1.0 - theta) * x0[k])

    def h(u):
        return u - c * sum(x0[j] * (u ** (Q[j] / Q[k]) if j in cert else 1.0) for j in range(len(Q)) if j != k)
    if h(1.0) <= 0.0:                      # feed already meets Theta: nothing can be cut
        return 0.0
    u = brentq(h, 1e-300, 1.0, xtol=1e-15)
    s = -np.log(u) / kap[k]
    return float(sum(F * x0[i] * ((1.0 - np.exp(-kap[i] * s)) / kap[i] if kap[i] > 0 else s)
                     for i in range(len(Q))) / PF)


def teto_certificado(Qm, F, xm, psi, PRmin, PPmax, phiR_min=1.0, phiP_max=1.0):
    """Theorem T: certified maximum area [m2]; inf when nothing can be guaranteed."""
    a = Qm * phiR_min * PRmin / F
    b = Qm * phiP_max * PPmax
    F0 = xm * F
    if a <= 0 or (1.0 - psi) * F0 - b / a <= 0:
        return np.inf
    return float(-np.log(((1.0 - psi) * F0 - b / a) / (F0 - b / a)) / a)


def piso_area(m_p, material, k, theta):
    """Area floor of one material for these problem data. With fugacity: Theorem P. Without: None (the caller keeps
    the ideal Rayleigh floor, which is proved for partial pressures)."""
    if not m_p.get('UseFugacity', False):
        return None
    c = cotas_fugacidade(m_p, material, k, theta)
    if not c['ok']:
        return 0.0
    Q = np.asarray(m_p['Q'][material] if isinstance(m_p['Q'], dict) else m_p['Q'], float)
    pares = ()   # D4 (26-Dec-2026): the pair key-valuable is not used; until then (c['v'],) if c['par_ok']
    return piso_certificado(Q, m_p['comp_f'], float(m_p['f_total']), float(m_p['P_Feed']), c['theta'], c['k'],
                            c['phimax'], pares)


def teto_area(m_p, material, k, theta):
    """Loss ceiling of one material. With fugacity: Theorem T. Without: None (the caller keeps the ideal ceiling)."""
    if not m_p.get('UseFugacity', False):
        return None
    c = cotas_fugacidade(m_p, material, k, theta)
    if not c['ok']:
        return np.inf
    Q = np.asarray(m_p['Q'][material] if isinstance(m_p['Q'], dict) else m_p['Q'], float)
    v = c['v']
    return teto_certificado(Q[v], float(m_p['f_total']), float(m_p['comp_f'][v]), float(m_p['MAX_LOSS_PERM']),
                            float(m_p['P_Feed']) - float(m_p['MAX_DP_RET']), float(m_p['MAX_P_PERM']),
                            c['phiRv_min'], c['phiPv_max'])
