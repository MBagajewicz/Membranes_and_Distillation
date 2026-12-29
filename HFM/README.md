# HFM: hollow fiber membrane model

This folder finds the hollow fiber membrane module with the smallest area that meets the separation limits.
On 29-Dec-2026 two parts were replaced: the **membrane simulator** and the **area cut** used in Set Trimming.
The rest of the workflow, the design variables and the format of the examples did not change.

## 1. Install and run

From the root of the repository:

```
python -m pip install -r HFM/requirements.txt
python Main.py
```

In `Main.py`, set `Selected_Model = 'HFM'` and `Selected_Example = 'Example7'` (or any other example). Nothing has to be
installed from `Libs_to_Install` any more; the simulator is found automatically in the folder `OptiMemm_Simulator`.
`Selected_Model = 'HFM_DC_2FEEDS'` runs the membrane and then the column. That one also needs Aspen Plus and `pywin32`.

## 2. What happens in a run

```mermaid
flowchart TD
    A["All combinations of L, D, (dfo, esp), Void_Frac"] --> B["Geometric cuts<br/>LD_LB_UB, esp_LB_UB"]
    B --> C["Area cut<br/>max_xret_proxy"]
    C --> D["Smart Enumeration<br/>candidates in increasing order of area"]
    D --> E["Simulate one candidate<br/>Calculations_HFM_Recovery"]
    E --> F{"Meets the limits of<br/>retentate and loss?"}
    F -- no --> D
    F -- yes --> G["Optimal module"]
    G --> H["Only in HFM_DC_2FEEDS: permeate = Feed 1<br/>and retentate = Feed 2 of the column"]
```

The candidates are simulated from the smallest area up, so the first one that meets the limits is the optimum.

## 3. What changed

### The simulator

| | Before (`HFM_Chu_V0.2.0`) | Now (`OptiMemm_Simulator`) |
|---|---|---|
| Numerical scheme along the fiber | upwind, first order | mean state of each cell, second order |
| Driving force | partial pressure | fugacity (default) or partial pressure |
| Error of the retentate composition, 20 cells | 0.0018 | 0.00002 |

The errors are for the optimum of `Example1` with partial pressures. The CO2 fraction in the retentate converges to
0.02820 when the mesh is refined; with 20 cells the old scheme gives 0.02999 and the new one 0.02817.

With fugacity, the flux of component i is

    J_i = Q_i (phi_R,i x_i P_R - phi_P,i y_i P_P)

where Q_i is the permeance, x_i and y_i the retentate and permeate mole fractions, P_R and P_P the pressures and phi the
fugacity coefficients from the Peng-Robinson equation of state. With `'UseFugacity': False`, every phi is 1, which is
the driving force of the former model.

### The area cut (`max_xret_proxy`)

The old cut estimated the retentate composition with the feed composition along the whole module. For large areas the
estimate transferred more gas than was fed, the calculated composition had no meaning, and good designs were removed. In
`Example1` of `HFM_DC_2FEEDS`, it removed 22102 of 26730 candidates, most of the feasible ones included.

The new cut calculates the minimum area with which any module could reach the retentate limit, and removes only the
candidates below it. The feasible designs were compared with the removed ones in 12 examples: no feasible design was
removed. The limit is the first value of `'MAX_COMP_RET AND MAX_REC_PERM'`; `'X_RET_KEY_MAX_PROXY'` is not used any more.

### Results will be different

Optimal areas change. Results files (`Results_*.txt`) written before 29-Dec-2026 belong to the former model.

| Example | Former model | New, partial pressure | New, fugacity |
|---|---|---|---|
| `HFM`, `Example1` (CO2/CH4) | 136.70 m2 | 130.58 m2 | 142.79 m2 |
| `HFM_DC_2FEEDS`, `Example1` (propylene/propane) | not finished | 100.39 m2 | 107.21 m2 |

`Example555` has no feasible design with fugacity: at the propylene limit of 0.49, 6.1 % of the propane is lost, and the
limit is 4.6 %. With partial pressures it has 7 feasible designs. Relax one of the two limits to use it with fugacity.

## 4. Options in `Model_Parameters`

All of these are optional. An example without them runs with the defaults.

| Entry | Default | Meaning |
|---|---|---|
| `UseFugacity` | `True` | `False` = partial pressures |
| `EOS` | `'PR'` | Equation of state: `'PR'` (Peng-Robinson) or `'HEOS'` (more accurate, slower) |
| `AXIAL_SCHEME` | `'second_order'` | `'upwind'` = first-order scheme of the former model |
| `SIM_TIME_BUDGET_S` | `10` | Maximum time for one candidate (s) |
| `iteration_tolerance` | `1e-6` | Tolerance of the mass balance loop |
| `max_num_iterations` | `2000` | Maximum number of iterations of that loop |
| `solver_tolerance` | `1e-6` | Tolerance of the least-squares solver |
| `ENERGY_CONVERGENCE_TOL` | `1e-2` | Tolerance of the temperature loop (K) |
| `K_POLYMER` | `0.2` | Thermal conductivity of the polymer, W/(m K); used if `'U'` is `None` |
| `SUPPORT_POROSITY` | `0.5` | Porosity of the fiber wall; used if `'U'` is `None` |

`EnthalpyMode` belonged to the former model and is ignored.

**When to use partial pressures.** The fugacity calculation is for gases. If the feed is liquid or partly condensed at
the feed temperature and pressure, use `'UseFugacity': False`. Examples 2, 3 and 6 (benzene/toluene) are in this case.

## 5. Messages on the screen

| Message | Meaning |
|---|---|
| `Simulation UNRESOLVED (not proven infeasible)` | The simulation did not converge or ran out of time. The candidate is skipped, but it could be good. Increase `SIM_TIME_BUDGET_S` and run it again before trusting the optimum. Details in `errored_candidates.log`, if it did not converge |
| `Simulation without a solution` | The pressure drop is larger than the available pressure. The candidate is infeasible |

## 6. Where to find things

| File | Content |
|---|---|
| `Examples_HFM.py` | Data of the examples |
| `Model/Constraints_and_OF_HFM.py` | Cuts, limits, lower bound and objective function |
| `Calculations/Calculations_HFM_Recovery.py` | Calls the simulator. `Simulate_HFM` runs it, `model_HFM_Recovery` returns the values compared with the limits, `model_HFM_Outlet` returns the outlet streams for the column |
| `Calculations/Calculations_HFM_Min_Area_XR_Comp.py` | Minimum area with partial pressures (Rayleigh floor) |
| `Calculations/Calculations_HFM_Fugacity_Area_Cuts.py` | Minimum area with fugacity |
| `../OptiMemm_Simulator/` | The simulator (see its README) |
| `../Common_Equations_MEM/Calculations_HFM_Transfer.py` | Sends the membrane outlets to the column |

Not used any more: `Libs_to_Install/HFM_Chu_V0.2.0` and `Calculations/Calculations_HFM_y_estimate.py`. They were kept
for comparison.
