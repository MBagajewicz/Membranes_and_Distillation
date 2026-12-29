"""Single source of the nodal transport properties (04-Oct-2026, code review C3).

CONSUMERS

  * pressure drop (`pressure_drop.update_pressures`): viscosity on both sides, all nodes;
  * hydraulics at the converged state (`hydraulics.hydraulic_profiles`): the same viscosity, for Re;
  * overall coefficient U (`U_Calculation`, through the `transport_source` of the CoolProp property objects,
    installed in `thermo_cache.thermo_reuse`): viscosity and conductivity node by node;
  * Reynolds cuts (`Constraints_and_OF_HFM._mu_dos_cortes`): a BOUND taken from the same table.

The choice of the viscosity source used to be written twice (pressure drop and hydraulics); it is now one function,
`viscosity_source`, called by both nodal consumers.

THE INTERFACE, TO PLUG IN A NEW MODEL (Wilke + density correction, Wassiljewa-Mason-Saxena, Chung)

An object installed in `sim.transport_table` with:

    viscosity_nodes(P, T, Z) -> ndarray     viscosity [Pa s] of all nodes at once (P, T: (n,), Z: (n, nc))
    viscosity(P, T, Z) -> float             the same at one node (English name: Common_Library)
    conductivity(P, T, Z) -> float          conductivity [W/(m K)] at one node

`transport_properties.TransportTable` is today's implementation. A new model must also state the bound of the bore viscosity
for the Reynolds cut (today `_mu_dos_cortes`, on the table): without a bound the cut is not safe.

With nothing installed, the pressure-drop viscosity is Herning-Zipperer over the scenario `MU` vector
(`HerningZippererViscosity`), and U takes viscosity and conductivity from CoolProp, as it always did.
"""
import numpy as np


class HerningZippererViscosity:
    """Herning-Zipperer over the pure components `props.MU` (weights x_i sqrt(M_i)): composition only, no P or T."""

    def __init__(self, props):
        """props: the scenario property object with the pure viscosity vector MU and molar masses M."""
        self.props = props

    def viscosity_nodes(self, P, T, Z):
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
        return float(self.viscosity_nodes(np.atleast_1d(P), np.atleast_1d(T), np.atleast_2d(Z))[0])


def viscosity_source(sim, props):
    """The nodal viscosity source: the installed table, or Herning-Zipperer, or None (per-node call in `props`)."""
    table = getattr(sim, "transport_table", None)
    if table is not None:
        return table
    if getattr(props, "method", None) == "HZ" and props.MU is not None and props.M is not None:
        return HerningZippererViscosity(props)
    return None


def viscosity_nodes(sim, props, P, T, Z):
    """Viscosity of all nodes [Pa s] from the simulator source (see `viscosity_source`)."""
    source = viscosity_source(sim, props)
    if source is not None:
        return np.asarray(source.viscosity_nodes(P, T, Z), dtype=float)
    return np.array([props.viscosity(Z[k], T=T[k], P=P[k]) for k in range(len(Z))], dtype=float)
