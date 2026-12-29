"""Conductivity with components that CoolProp does not model (16-Oct-2026, at the author's request).

WHEN IT APPLIES

With `'U': None` (U computed node by node) and no transport table (`TRANSPORT_TABLE` false), `UCalculation` asks
CoolProp, in the HEOS fallback state of `MixPropertiesCoolPropHEOS`, for the mixture viscosity and conductivity at each
node. CoolProp has no conductivity model for H2S, and with H2S present the MIXTURE call fails as a whole: every
candidate ended with `UCalculation could not obtain: ['conductivity']`.

WHAT IT DOES

The CoolProp conductivity of the mixture WITHOUT the unmodelled components, which carries the density correction, is
multiplied by the ratio of the dilute-gas conductivities of the whole mixture and of the mixture without them, both by
Wassiljewa-Mason-Saxena (`mixture_conductivity`), with the unmodelled pure component by Chung and the pure components
at the node T:

    k = k_CoolProp(without) * k_WMS(whole) / k_WMS(without)

So the unmodelled component enters through the decided mixing rule (SS3dc); from 16-Oct to the morning after (SS3da)
it was simply ignored. The viscosity stays that of the whole mixture, by the same fallback-state computation (HEOS,
same composition, gas phase, same `safe_update_gas` attempts). The source enters as `sim.transport_fallback` and only
reaches U (`thermo_cache`): the pressure drop and the Reynolds cut do not see it. When every component has a model,
`scenario_source` returns None and nothing changes.

HOW MUCH IT ERRS

The share of the unmodelled component is dilute gas (no density correction, which waits for Arge and Miguel). With 3 %
H2S in S3, the feed conductivity is 0.0383 W/(m K) (0.0391 ignoring H2S), and conductivity enters U, which moves the
result little (SS3bm). The transport table (`TRANSPORT_TABLE`) remains the default option.
"""
import numpy as np

import CoolProp
import CoolProp.CoolProp as CP
from CoolProp.CoolProp import AbstractState, PT_INPUTS

_NO_MODEL = {}
_CACHE = {}


def components_without_conductivity(comp_names, T=300.0):
    """Indices of the components for which CoolProp has no conductivity model (gas at 1 bar)."""
    outside = []
    for i, c in enumerate(comp_names):
        if c not in _NO_MODEL:
            try:
                CP.PropsSI('L', 'T', float(T), 'P', 1e5, c)
                _NO_MODEL[c] = False
            except Exception:
                _NO_MODEL[c] = True
        if _NO_MODEL[c]:
            outside.append(i)
    return outside


def _update_gas(st, P, T):
    """The attempts of `MixPropertiesCoolPropHEOS.safe_update_gas` (temperature clipped, gas phase)."""
    T = float(np.clip(T, 150.0, 1000.0))
    st.specify_phase(CoolProp.iphase_gas)
    err_value = None
    for P_t, T_t in ((P, T), (P, T + 1e-8), (P, T + 1e-5), (P * 0.999, T)):
        try:
            st.update(PT_INPUTS, float(P_t), float(T_t))
            return
        except Exception as e:
            err_value = e
    raise err_value


class PartialConductivity:
    """Viscosity of the whole mixture [Pa s] and conductivity of the mixture without the unmodelled components [W/(m K)] (HEOS)."""

    def __init__(self, comp_names, outside):
        """comp_names: the mixture; outside: indices of the components without a CoolProp conductivity model."""
        self.comp_names = list(comp_names)
        self.outside = list(outside)
        self.inside = [i for i in range(len(self.comp_names)) if i not in self.outside]
        self.ignored = [self.comp_names[i] for i in self.outside]
        self._full = AbstractState('HEOS', '&'.join(self.comp_names))
        self._partial = AbstractState('HEOS', '&'.join(self.comp_names[i] for i in self.inside))
        self._M = np.array([CP.PropsSI('M', c) for c in self.comp_names])

    def viscosity(self, P, T, Z):
        """Viscosity of the whole mixture at one node [Pa s]."""
        self._full.set_mole_fractions(list(np.asarray(Z, dtype=float)))
        _update_gas(self._full, P, T)
        return self._full.viscosity()

    def conductivity(self, P, T, Z):
        """Conductivity at one node [W/(m K)], with the unmodelled components by Wassiljewa-Mason-Saxena and Chung."""
        z = np.asarray(Z, dtype=float)[self.inside]
        z = z / max(z.sum(), 1e-300)
        if len(self.inside) > 1:
            self._partial.set_mole_fractions(list(z))
        _update_gas(self._partial, P, T)
        k_without = self._partial.conductivity()
        from .mixture_conductivity import dilute_pure, wassiljewa_mason_saxena
        Tn = round(float(np.clip(T, 150.0, 1000.0)), 1)
        kp, mup = zip(*(dilute_pure(c, Tn) for c in self.comp_names))
        kp, mup = np.array(kp), np.array(mup)
        x = np.asarray(Z, dtype=float)
        x = x / max(x.sum(), 1e-300)
        full = wassiljewa_mason_saxena(x, kp, mup, self._M)
        without = wassiljewa_mason_saxena(z, kp[self.inside], mup[self.inside], self._M[self.inside])
        return k_without * full / without


def scenario_source(m_p):
    """The source of the scenario, or None when every component has a conductivity model (or none has)."""
    comps = tuple(m_p['COMPONENTS'])
    if comps not in _CACHE:
        outside = components_without_conductivity(comps, m_p.get('T', 300.0))
        _CACHE[comps] = PartialConductivity(comps, outside) if outside and len(outside) < len(comps) else None
    return _CACHE[comps]
