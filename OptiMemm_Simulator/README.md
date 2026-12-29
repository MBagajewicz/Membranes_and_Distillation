# OptiMemm_Simulator

Hollow fiber membrane simulator called by `HFM/Calculations/Calculations_HFM_Recovery.py` (second-order axial scheme,
fugacity or partial pressure driving force, pressure drop, energy balance). It replaces `HFM_Chu_V0.2.0`, which was
first-order upwind.

- `HFM/Models_Library/HFM_Library/src/Simulator_HFM`: the simulator (see its README).
- `Classes/Common_Library/src/Common`: streams, membrane permeance and physical properties.

Nothing has to be installed from this folder: `Calculations_HFM_Recovery.py` adds both `src` folders to the path.
The files are an unmodified copy of the ones in João Tupinambá's repository, so changes should be made there first.
Some comments cite documents and tools of that repository that are not here.
