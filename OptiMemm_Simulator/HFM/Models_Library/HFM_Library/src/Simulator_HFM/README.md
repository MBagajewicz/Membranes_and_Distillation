# Simulator_HFM: map of the package

Scalar simulator of one hollow fiber membrane module (counter-current, shell-side feed, sealed bore end). User
documentation of the library: `../../README.md`. History of every change: `SIMULATOR_CHANGELOG.md` at the repository
root (search by section, e.g. `SS3ea`). This file is the developer map: what each file does and how a run flows.

## How a run flows

```
SimulatorRunHFM.run()                          Simulator_Run_HFM.py
  _run_ladder()                                rungs: cumulative sum, implicit march, least squares
                                               (the last one only without fugacity, since 28-Nov-2026)
    _run_impl()                                one attempt with the rung's flags
      _prepara(v)                              properties, feed, axial scheme, mesh
      _chute_inicial(v)                        warm or cold guess, initial mass balance, initial T
      outer loop (max_num_iterations):
        _ramos_fugacidade(v)                   branches 1 and 3: fixed point on the fugacities
          or _ramo_queda_de_pressao(v)         branch 2: damped fixed point on the pressure profile
        _passada_massa(v)                      compositions, membrane flux, sealed end, results of the pass
        _passada_energia(v)                    energy Newton and damped T update; True when converged
      _portao_final(v)                         residual gate on the returned state (portao.py)
      _orvalho(v)                              lazy dew-point source
      _hidraulica_e_chute_quente(v)            velocities, Reynolds, warm-start profiles, results
  phi-every-pass retry, time budget, containment of unexpected errors
```

`v` is a `SimpleNamespace` with the variables of the candidate (the locals of the former 995-line `_run_impl`). Each
method states in its docstring what it reads from and writes to `v`. Per-candidate state that must survive between
calls (pressure clamp flag, cached phi and its refresh counter, lagged Z, reused property objects) lives on the
simulator instance; the docstrings of `pressure_drop`, `fugacity`, `thermo_cache`, `portao` and `hidraulica` list it.

Failure contract (`falhas.py`): `SimulationNotConverged` moves to the next rung, and `RungNotConverged` (the march,
the mass least squares or the energy balance did not converge) is one of them; with the ladder exhausted, the whole ladder is redone once
from a cold start with phi at every pass (the last attempt, 03-Dec-2026), and what this attempt does not resolve is
UNRESOLVED. A pressure clamp on a non-converged iterate is never a verdict (finding V.A1 of the review of 28-Nov). `PressureDropInfeasible` (raised on a converged solution: P² <= 0, P_R <= 0 or a non-finite pressure; since 17-Dec-2026, SS3fb, P_R <= P_P is not a violation and P_P above the feed is only an iterate clamp) is a pressure-drop verdict; `PermeadoReverso` (F_P <= 0 at a node k < N, or no forward flux at the sealed end, in the converged solution: outside the model) gives an UNRESOLVED result; `SimulationTimeout` gives an UNRESOLVED result
(`timed_out`); any other exception gives an UNRESOLVED result (`errored`) and a line in the errored log. A candidate
that is not resolved is never reported as infeasible.

## Files

| file | role |
|---|---|
| `Simulator_Run_HFM.py` | `SimulatorRunHFM`: configuration, solver ladder, outer loop, results |
| `Simulator_Geometry_HFM.py` | module geometry, axial mesh (uniform, geometric, Courant-adaptive) |
| `Simulator_Results_HFM.py` | results object: profiles, lazy dew check, Excel export |
| `Mass_Balance_HFM/Mass_Balance_Without_Pressure_Drop_HFM.py` | partial-pressure mass balance: residual, Jacobian, fixed point by cumulative sum, implicit march (`marcha_implicita`, `implicit_permeation_cell`) |
| `Mass_Balance_HFM/Mass_Balance_With_Fugacity_HFM.py` | fugacity mass balance at frozen fugacity: residual, Jacobian, cumulative-sum solve, march |
| `Mass_Balance_HFM/Mass_Balance_Solver_HFM.py` | chooses the mass path (cumulative sum, march, least squares with permeance homotopy) and checks the global balance |
| `Energy_Balance_HFM/Energy_Balance_HFM.py` | energy residual and Jacobian (upwind and second order, sealed-end closure) |
| `Energy_Balance_HFM/Energy_Balance_Solver_HFM.py` | Newton with line search for the temperatures (least squares in `_solve_lsq`) |
| `Energy_Balance_HFM/U_Calculation.py` | overall heat transfer coefficient U from the two film coefficients and the wall |
| `segunda_ordem.py` | second-order scheme: mean-state driving force, mean pressure, tip composition (`composicao_ponta`) |
| `pressure_drop.py` | shell and bore pressure drop, node by node, with the clamp flag |
| `fugacity.py` | fugacities of the outer loop, phi refresh cadence, phi sanitizing |
| `thermo_cache.py` | reuse of the CoolProp property objects between passes |
| `transporte.py` | transport table of the scenario (viscosity and conductivity factors on a P, T, x grid) |
| `fontes_transporte.py` | single source of nodal transport properties (table or CoolProp) |
| `viscosidade_mistura.py` | dilute plus residual gas-mixture viscosity, reference for the table |
| `condutividade_mistura.py` | dilute gas-mixture conductivity (Wassiljewa with Mason-Saxena phi, Chung) |
| `condutividade_parcial.py` | conductivity when CoolProp has no model for a component |
| `compositions.py` | total flows and compositions of both streams, node by node |
| `convergence.py` | outer-loop diagnosis (`classify_outer`) and the adaptive relaxation step (`passo_adaptativo`) |
| `warm_start.py` | interpolation of a converged profile onto the next candidate's mesh |
| `dew_point.py` | phase-stability screening at T - approach |
| `portao.py` | final residual gate: is the returned state a solution of the equations? |
| `hidraulica.py` | velocity and Reynolds profiles at the converged state |
| `Simulation_Deadline.py` | cooperative wall-clock budget of one simulation |
| `error_log.py` | log of candidates skipped after an unexpected error |
| `logs_corrida.py` | where the candidate logs of a run go (next to the results, one per scenario) |

## Checking a change

- Golden master, bit for bit: `python mesh_study/golden_master.py conferir privado <base>` (three bases: upwind,
  second order, second order with tip extrapolation; `tests/test_golden_master.py`).
- Branches the golden master does not run (fugacity, pressure drop and energy switched on and off, rungs 2 and 3
  forced): `tools/revisao_codigo_24nov/ramos_28nov/ramos.py`.
- Test suite: `python -m pytest tests` (fast only: `-m "not lento"`).
