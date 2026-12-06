# HydroPol2D MATLAB v1.19.0

HydroPol2D MATLAB 1.19.0 goes with HydroPol2D Studio 0.10.1, the Case Builder 0.2.0 and HydroBathyDEM 0.4.0. It runs the model packages and starter models that Studio exports (see the [starter models](https://marcusnobrega-eng.github.io/HydroPol2D-docs/manual/starter-models/overview)).

## Changed results

- **Full momentum: the well-balanced scheme of Studio.** HLL fluxes with hydrostatic reconstruction at every face, the conservative momentum update, and the wall pressure kept on outlet faces. The earlier centred-slope form is removed. It moved still water on uneven ground, and its dam-break error did not fall with the cell size. Full-momentum results change from 1.19.0-rc2. On the same inputs MATLAB and Studio give the same results: on the Pirapama dam break (SNISB 7866, 30 m, 24 h) their flood maps overlap with a critical success index of 0.99 and their outlet hydrographs have an NSE of 0.994.
- **Water quality: water-limited wash-off**, as in Studio. Through each face, the pollutant that leaves is the smaller of the wash-off law and the cell's pollutant mixed in the water that leaves. A cell loses at most the share of its pollutant that it loses of its water, so no sub-steps are needed.

## Other changes

- **Speed.** The MATLAB profiler no longer runs inside the time loop.
- **SNISB dam-break application** (`Applications/SNISB`). It writes the soil fields the current model needs, so SNISB cases run again.
- The main script is `run_HydroPol2D.m`; `HydroPol2D_V115.m` still runs it.
- A small Stanford template workbook that runs on a laptop.
- Case workbooks no longer carry other cases' map lists, gauge names and rain gauges.
- Initial maps without a white seam in the PDFs, readable flow accumulation, and whole-metre tick labels on inundation maps.
- Release checks run the canopy compare step after its driver, and a pass file left by an earlier run no longer counts.
- The README explains what MATLAB, Studio and the Case Builder are, with a quick start, the examples and their data sources.

## Validation

- Full momentum (`Validation/Hydrodynamics/FullMomentum`): 5 of 5 pass. Tilted plane NSE 0.881, V-tilted mass error 3.3e-12 %, Ritter dam-break NSE 0.9993, lake at rest over stepped terrain kept to 4.4e-16 m, prescribed stage passes. The non-breaking wave passes (NSE 0.9997).
- The fast release profile passes: 42 of 42 checks (`Validation/scripts/run_validation_release.py --profile fast`).

## Known limits

- MATLAB snow still uses the noon sun for every step, so its snow results differ from Studio's, which follow the sun's daily cycle.
- Full momentum and rain on hillslopes: where rain water is thinner than the height step between cells, full momentum does not follow the kinematic limit. Use local inertial for rain on hillslopes.
