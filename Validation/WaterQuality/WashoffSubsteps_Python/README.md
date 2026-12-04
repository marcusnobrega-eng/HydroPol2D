# Water-limited wash-off (VAL-WQ-WATERLIMIT-001)

Purpose: `build_up_wash_off.m` washes off pollutant the way HydroPol2D Studio does, so the two
models give the same pollutant masses and export.

Through each face the pollutant out is

min(C_3 Q^C_4 B, B Q / (V + Q_out dt)),

where B is the pollutant mass in the cell, Q the face outflow, V the water left in the cell
after the step and Q_out the cell's total outflow. A cell then loses at most the share of its
pollutant that it loses of its water. The step needs no sub-steps, the model time step is not
limited by water quality (`tmin_wq` is the whole step), and only outflow carries pollutant.
MATLAB keeps its own units and options: `C_3` per hour with W in kg/h, the rating-curve
wash-off and the outlet direction.

The check runs one 120 s step on a 3 x 4 grid, with flows in all four directions and out of
every side, a depth left after the step in every cell, and C_3 large enough that the water
limit binds; one cell is below `min_Bt`. The masses and the total export are compared with
Studio's water-limited `mass_based_washoff_step` on the same numbers, to 1e-12 kg.

Run:

```matlab
cd HydroPol2D_Model/Validation/WaterQuality/WashoffSubsteps_Python
run_washoff_substep_check
```

The MATLAB run writes `washoff_inputs.csv`. To remake `python_reference.csv` from it:

```bash
PYTHONPATH=<HydroPol2D-Python>/src <venv>/bin/python make_python_reference.py
```
