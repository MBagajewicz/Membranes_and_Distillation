# OptiMemm_Simulator

Simulator of one hollow fiber membrane module: counter-current flow, feed on the shell side, permeate inside the fibers,
one fiber end closed. It is called by `HFM/Calculations/Calculations_HFM_Recovery.py`, which adds both `src` folders to the
Python path, so nothing has to be installed from here. To use the model, start with `HFM/README.md`.

- `HFM/Models_Library/HFM_Library/src/Simulator_HFM`: the simulator. Its README explains how a run flows and what each
  file does.
- `Classes/Common_Library/src/Common`: streams, membrane permeance and physical properties.

## Minimal example

Run it from the root of the repository. It simulates one module of `Example7` and prints its outlets.

```python
import numpy as np
from HFM.Examples_HFM import Example7
from HFM.Calculations.Calculations_HFM_Nf import Number_of_fibers
from HFM.Calculations.Calculations_HFM_Recovery import Simulate_HFM

m_p = Example7['Equipment1']['Model_Parameters']
L, D, dfo, esp, void = 0.78, 0.1167, 280e-6, 20e-6, 0.46      # m, m, m, m, -
r = Simulate_HFM(L, D, dfo, dfo - 2 * esp, void, m_p, Number_of_fibers(D, dfo, void))

print(r.feasible)                    # False = no solution, or not resolved (see r.infeasible_reason)
print(r.ZRet[-1], r.FRet[-1])        # retentate outlet: mole fractions, flow (mol/s)
print(r.ZPerm[0], r.FPerm[0])        # permeate outlet: mole fractions, flow (mol/s)
```

Profiles are arrays along the module: index 0 is the feed end, where the permeate leaves, and index -1 is the closed end,
where the retentate leaves.

## Words used in the comments

| Word | Meaning |
|---|---|
| node, volume (cell) | The module is divided into N volumes; the N + 1 nodes are their limits |
| tip, sealed end | The closed end of the fibers, where the permeate flow is zero |
| phi | Fugacity coefficient |
| rung, ladder | The solvers are tried in order, from the fastest to the most robust |
| warm start, cold start | Start from the profile of a previous simulation, or from a simple guess |
| gate | Final check that the returned profile satisfies the equations |
| UNRESOLVED | Not converged or out of time; not the same as infeasible |
| S0 to S5 | Test cases used in the development |

Codes such as `SS3dj`, task or review numbers, and files in `docs/`, `tools/`, `tests/`, `mesh_study/` and `HFM/Batch/`
refer to the development repository of João Tupinambá and are not here. They record the history of a decision and are
not needed to use the simulator.

## Relation to the development repository

The calculations are the same as in the development repository. Here the names, messages and comments that were in
Portuguese were translated, so the files are not identical. Main names, for whoever brings an update:

| Here | Development repository |
|---|---|
| `second_order.py` | `segunda_ordem.py` |
| `failures.py` | `falhas.py` |
| `residual_gate.py` | `portao.py` |
| `hydraulics.py` | `hidraulica.py` |
| `transport_properties.py` | `transporte.py` |
| `transport_sources.py` | `fontes_transporte.py` |
| `mixture_viscosity.py` | `viscosidade_mistura.py` |
| `mixture_conductivity.py` | `condutividade_mistura.py` |
| `partial_conductivity.py` | `condutividade_parcial.py` |
| `run_logs.py` | `logs_corrida.py` |
| `Calculations_HFM_Fugacity_Area_Cuts.py` | `Calculations_HFM_Cortes_Fugacidade.py` |
| `AXIAL_SCHEME` | `ESQUEMA_AXIAL` |
| `axial_scheme` | `esquema_axial` |
| `tip_closure` | `fechamento_ponta` |
| `tip_composition` | `composicao_ponta` |
| `axial_stiffness_cutoff` | `corte_rigidez_axial` |
| `axial_mean_P` | `media_P_axial` |
| option `'second_order'` | `'segunda_ordem'` |
| option `'balance'` | `'balanco'` |
| option `'extrapolation'` | `'extrapolacao'` |
| option `'half_volume'` | `'meio_volume'` |
| option `'ytip_last'` | `'ytip_ultimo'` |
| option `'mean_flows'` | `'media_vazoes'` |
