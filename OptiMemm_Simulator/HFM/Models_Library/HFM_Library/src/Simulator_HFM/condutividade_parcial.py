"""Conductivity with components that CoolProp does not model (16-Oct-2026, at the author's request).

WHEN IT APPLIES

With `'U': None` (U computed node by node) and no transport table (`TRANSPORT_TABLE` false), `UCalculation` asks
CoolProp, in the HEOS fallback state of `MixPropertiesCoolPropHEOS`, for the mixture viscosity and conductivity at each
node. CoolProp has no conductivity model for H2S, and with H2S present the MIXTURE call fails as a whole: every
candidate ended with `UCalculation could not obtain: ['conductivity']`.

WHAT IT DOES

The CoolProp conductivity of the mixture WITHOUT the unmodelled components, which carries the density correction, is
multiplied by the ratio of the dilute-gas conductivities of the whole mixture and of the mixture without them, both by
Wassiljewa-Mason-Saxena (`condutividade_mistura`), with the unmodelled pure component by Chung and the pure components
at the node T:

    k = k_CoolProp(without) * k_WMS(whole) / k_WMS(without)

So the unmodelled component enters through the decided mixing rule (SS3dc); from 16-Oct to the morning after (SS3da)
it was simply ignored. The viscosity stays that of the whole mixture, by the same fallback-state computation (HEOS,
same composition, gas phase, same `safe_update_gas` attempts). The source enters as `sim.transport_fallback` and only
reaches U (`thermo_cache`): the pressure drop and the Reynolds cut do not see it. When every component has a model,
`fonte_do_cenario` returns None and nothing changes.

HOW MUCH IT ERRS

The share of the unmodelled component is dilute gas (no density correction, which waits for Arge and Miguel). With 3 %
H2S in S3, the feed conductivity is 0.0383 W/(m K) (0.0391 ignoring H2S), and conductivity enters U, which moves the
result little (SS3bm). The transport table (`TRANSPORT_TABLE`) remains the default option.
"""
import numpy as np

import CoolProp
import CoolProp.CoolProp as CP
from CoolProp.CoolProp import AbstractState, PT_INPUTS

_SEM_MODELO = {}
_CACHE = {}


def componentes_sem_condutividade(componentes, T=300.0):
    """Indices of the components for which CoolProp has no conductivity model (gas at 1 bar)."""
    fora = []
    for i, c in enumerate(componentes):
        if c not in _SEM_MODELO:
            try:
                CP.PropsSI('L', 'T', float(T), 'P', 1e5, c)
                _SEM_MODELO[c] = False
            except Exception:
                _SEM_MODELO[c] = True
        if _SEM_MODELO[c]:
            fora.append(i)
    return fora


def _atualiza_gas(st, P, T):
    """As tentativas de `MixPropertiesCoolPropHEOS.safe_update_gas` (temperatura presa, fase gas)."""
    T = float(np.clip(T, 150.0, 1000.0))
    st.specify_phase(CoolProp.iphase_gas)
    erro = None
    for P_t, T_t in ((P, T), (P, T + 1e-8), (P, T + 1e-5), (P * 0.999, T)):
        try:
            st.update(PT_INPUTS, float(P_t), float(T_t))
            return
        except Exception as e:
            erro = e
    raise erro


class CondutividadeParcial:
    """Viscosity of the whole mixture [Pa s] and conductivity of the mixture without the unmodelled components [W/(m K)] (HEOS)."""

    def __init__(self, componentes, fora):
        """componentes: the mixture; fora: indices of the components without a CoolProp conductivity model."""
        self.componentes = list(componentes)
        self.fora = list(fora)
        self.dentro = [i for i in range(len(self.componentes)) if i not in self.fora]
        self.ignorados = [self.componentes[i] for i in self.fora]
        self._cheia = AbstractState('HEOS', '&'.join(self.componentes))
        self._parcial = AbstractState('HEOS', '&'.join(self.componentes[i] for i in self.dentro))
        self._M = np.array([CP.PropsSI('M', c) for c in self.componentes])

    def viscosity(self, P, T, Z):
        """Viscosity of the whole mixture at one node [Pa s]."""
        self._cheia.set_mole_fractions(list(np.asarray(Z, dtype=float)))
        _atualiza_gas(self._cheia, P, T)
        return self._cheia.viscosity()

    def conductivity(self, P, T, Z):
        """Conductivity at one node [W/(m K)], with the unmodelled components by Wassiljewa-Mason-Saxena and Chung."""
        z = np.asarray(Z, dtype=float)[self.dentro]
        z = z / max(z.sum(), 1e-300)
        if len(self.dentro) > 1:
            self._parcial.set_mole_fractions(list(z))
        _atualiza_gas(self._parcial, P, T)
        k_sem = self._parcial.conductivity()
        from .condutividade_mistura import puro_diluido, wassiljewa_mason_saxena
        Tn = round(float(np.clip(T, 150.0, 1000.0)), 1)
        kp, mup = zip(*(puro_diluido(c, Tn) for c in self.componentes))
        kp, mup = np.array(kp), np.array(mup)
        x = np.asarray(Z, dtype=float)
        x = x / max(x.sum(), 1e-300)
        cheia = wassiljewa_mason_saxena(x, kp, mup, self._M)
        sem = wassiljewa_mason_saxena(z, kp[self.dentro], mup[self.dentro], self._M[self.dentro])
        return k_sem * cheia / sem


def fonte_do_cenario(m_p):
    """The source of the scenario, or None when every component has a conductivity model (or none has)."""
    comps = tuple(m_p['COMPONENTS'])
    if comps not in _CACHE:
        fora = componentes_sem_condutividade(comps, m_p.get('T', 300.0))
        _CACHE[comps] = CondutividadeParcial(comps, fora) if fora and len(fora) < len(comps) else None
    return _CACHE[comps]
