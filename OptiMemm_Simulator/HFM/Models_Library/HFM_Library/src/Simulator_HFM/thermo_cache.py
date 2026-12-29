"""Reuse of the CoolProp property objects between iterations.

Moved out of `Simulator_Run_HFM` in the mechanical split of 10-Sep-2026 (step 2), same bodies, `self` -> `sim`.
`energy_bulk_props` says what the energy path needs evaluated; `thermo_reuse` keeps the object that evaluates it on
the simulator (`setattr(sim, attr, obj)`), rebuilt only when the mesh, the component set or the phase changes. The
class still exposes `_energy_bulk_props` and `_thermo_reuse`.
"""
from Common.PhysicalProperties.CoolProp.Mix_Properties_CoolProp_HEOS import MixPropertiesCoolPropHEOS


def energy_bulk_props(sim):
    """Bulk properties the ENERGY path must have evaluated.

    The property class only evaluates the full transport set for
    `eos == "HEOS"`; under "PR" -- which every scenario uses -- it defaults to
    `hmolar` alone. That silently broke two things:

      * `UCalculation` needs conductivity, viscosity, cpmass, molar_mass and
        rhomass, so activating it (`U = None`) raised
        `KeyError: 'conductivity'` immediately;
      * the energy Jacobian reads `.get("cpmolar", 30.0)`, so with cpmolar
        absent it always fell back to a hardcoded 30 J/mol.K despite the
        comment claiming an exact Cp.

    So the energy path now states its requirements explicitly instead of
    depending on the EOS default.

    18-Set-2026: when a transport table is installed, `conductivity` and
    `viscosity` are NOT requested from the backend -- the table supplies them
    in `update_state`. That is the whole saving: those two were 67% of the
    candidate's wall clock (SS3bq), and asking for them and then overwriting
    the answer would have saved nothing.

    Contract with the simulator (28-Nov-2026, review of 24-Nov, item 12; list checked on the syntax tree):
    reads `sim.heat_transfer_coef`, `sim.transport_table` and `sim.transport_fallback`. Writes nothing.
    """
    props = ["hmolar", "cpmolar"]
    if sim.heat_transfer_coef is None:  # U computed -> UCalculation active (0 = adiabatic, SS3cs)
        props += ["cpmass", "molar_mass", "rhomass"]
        if (getattr(sim, "transport_table", None) is None
                and getattr(sim, "transport_fallback", None) is None):
            props += ["conductivity", "viscosity"]
    return props


def thermo_reuse(sim, attr, components, P, T, Z, force_gas, NCells, com_transporte=True):
    """Reuse a cached CoolProp property object across the outer iterations
    of one candidate (updating P/T/Z in place via set_conditions) instead of
    rebuilding the NStates AbstractState objects every iteration. Rebuilt
    only if the node count, component set, or phase flag changes.

    Contract with the simulator (28-Nov-2026, review of 24-Nov, item 12; list checked on the syntax tree):
    reads `sim.eospackage`, `sim.transport_table`, `sim.transport_fallback` and the object stored in `sim.<attr>`;
    calls `sim._energy_bulk_props`. Writes `sim.<attr>` (`_thermo_ret_cache`, `_thermo_perm_cache`,
    `_thermo_memb_cache`, `_thermo_ponta_cache`), reused in the next pass.
    """
    want = sim._energy_bulk_props()
    obj = getattr(sim, attr, None)
    if (obj is None or obj.NStates != NCells + 1
            or list(getattr(obj, "components", [])) != list(components)
            or bool(obj.force_gas_phase) != bool(force_gas)
            or set(want) - set(getattr(obj, "bulk_props", []))):
        obj = MixPropertiesCoolPropHEOS(
            components=components, P=P, T=T, Z=Z,
            force_gas_phase=force_gas, eos=sim.eospackage,
            bulk_props=want)
        setattr(sim, attr, obj)
    else:
        obj.set_conditions(P=P, T=T, Z=Z)
    # Re-installed on every call, not only on rebuild: the table is a property
    # of the SCENARIO, and a cached object may have been built before it was
    # attached to the simulator.
    # 16-Oct-2026: without a table, `transport_fallback` (condutividade_parcial) supplies the U when a component has
    # no conductivity model in CoolProp; it is None otherwise, which keeps the old behaviour.
    # 25-Nov-2026 (SS3dy; item 3 of the review of 24-Nov): com_transporte=False for the objects whose viscosity and
    # conductivity nobody reads. U uses only retentate and permeate; membrane and tip enter with enthalpy and c_p, and
    # the table was queried for them at every update without the number being used.
    obj.transport_source = ((getattr(sim, "transport_table", None)
                             or getattr(sim, "transport_fallback", None)) if com_transporte else None)
    return obj
