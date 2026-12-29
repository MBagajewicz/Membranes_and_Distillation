"""Single source of the nodal transport properties (04-Oct-2026, code review C3).

CONSUMERS

  * pressure drop (`pressure_drop.update_pressures`): viscosity on both sides, all nodes;
  * hydraulics at the converged state (`hidraulica.perfis_hidraulicos`): the same viscosity, for Re;
  * overall coefficient U (`U_Calculation`, through the `transport_source` of the CoolProp property objects,
    installed in `thermo_cache.thermo_reuse`): viscosity and conductivity node by node;
  * Reynolds cuts (`Constraints_and_OF_HFM._mu_dos_cortes`): a BOUND taken from the same table.

The choice of the viscosity source used to be written twice (pressure drop and hydraulics); it is now one function,
`fonte_de_viscosidade`, called by both nodal consumers.

THE INTERFACE, TO PLUG IN A NEW MODEL (Wilke + density correction, Wassiljewa-Mason-Saxena, Chung)

An object installed in `sim.transport_table` with:

    viscosidade_nos(P, T, Z) -> ndarray     viscosity [Pa s] of all nodes at once (P, T: (n,), Z: (n, nc))
    viscosity(P, T, Z) -> float             the same at one node (English name: Common_Library)
    conductivity(P, T, Z) -> float          conductivity [W/(m K)] at one node

`transporte.TabelaTransporte` is today's implementation. A new model must also state the bound of the bore viscosity
for the Reynolds cut (today `_mu_dos_cortes`, on the table): without a bound the cut is not safe.

With nothing installed, the pressure-drop viscosity is Herning-Zipperer over the scenario `MU` vector
(`ViscosidadeHerningZipperer`), and U takes viscosity and conductivity from CoolProp, as it always did.
"""
import numpy as np


class ViscosidadeHerningZipperer:
    """Herning-Zipperer over the pure components `props.MU` (weights x_i sqrt(M_i)): composition only, no P or T."""

    def __init__(self, props):
        """props: the scenario property object with the pure viscosity vector MU and molar masses M."""
        self.props = props

    def viscosidade_nos(self, P, T, Z):
        """Herning-Zipperer viscosity of all nodes at once [Pa s]; Z: (n, nc)."""
        # Same computation, in the same order, as `update_pressures` did inside until 04-Oct-2026 (bit for bit).
        props = self.props
        _sqrtM = np.sqrt(np.asarray(props.M, dtype=float))
        _muw = np.asarray(props.MU, dtype=float) * _sqrtM
        _mu_mean = float(np.mean(props.MU))
        Z = np.asarray(Z, dtype=float)
        s = Z.sum(axis=1)
        Y = Z / np.maximum(s[:, None], 1e-300)
        v = (Y * _muw).sum(axis=1) / np.maximum((Y * _sqrtM).sum(axis=1), 1e-12)
        v[s < 1e-12] = _mu_mean   # empty composition: mean of the pure components, like the per-node _viscosity_HZ
        return v

    def viscosity(self, P, T, Z):
        """The same at one node [Pa s]."""
        return float(self.viscosidade_nos(np.atleast_1d(P), np.atleast_1d(T), np.atleast_2d(Z))[0])


def fonte_de_viscosidade(sim, props):
    """The nodal viscosity source: the installed table, or Herning-Zipperer, or None (per-node call in `props`)."""
    tab = getattr(sim, "transport_table", None)
    if tab is not None:
        return tab
    if getattr(props, "method", None) == "HZ" and props.MU is not None and props.M is not None:
        return ViscosidadeHerningZipperer(props)
    return None


def viscosidade_nos(sim, props, P, T, Z):
    """Viscosity of all nodes [Pa s] from the simulator source (see `fonte_de_viscosidade`)."""
    fonte = fonte_de_viscosidade(sim, props)
    if fonte is not None:
        return np.asarray(fonte.viscosidade_nos(P, T, Z), dtype=float)
    return np.array([props.viscosity(Z[k], T=T[k], P=P[k]) for k in range(len(Z))], dtype=float)
