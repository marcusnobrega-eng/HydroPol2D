#!/usr/bin/env python3
"""Run the self-contained HydroPol2D release checks.

Each MATLAB driver runs in a fresh process. This prevents workspace and path
state from one validation case changing another case. The script records the
case-level pass/fail tables produced by each driver and fails only when a
report-ready result is not a pass. Diagnostic rows remain visible in the
summary but do not block a release.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
import shutil
import subprocess
import sys
import time


@dataclass(frozen=True)
class Check:
    name: str
    driver: str
    pass_file: str | None = None
    profile: str = "full"
    post: str | None = None  # Python script that writes the pass file from the driver's output


CHECKS = (
    Check("bundled TopoToolbox runtime", "", profile="fast"),
    Check("canopy interception", "Validation/Canopy_Interception/SingleCell_Storage_Balance/run_canopy_interception_model.m", "Validation/Canopy_Interception/SingleCell_Storage_Balance/Outputs/Validation/Pass_Fail.csv", "fast", post="Validation/Canopy_Interception/SingleCell_Storage_Balance/compare_canopy_interception.py"),
    Check("snow", "Validation/Snow/ColdWarmPartition_Melt/run_snow_model.m", "Validation/Snow/ColdWarmPartition_Melt/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("layered-soil dynamics", "Validation/Infiltration/LayeredSoil_Profile/run_layered_soil_dynamics_test.m", "Validation/Infiltration/LayeredSoil_Profile/Outputs/Validation/Layered_Dynamics_Pass_Fail.csv", "fast"),
    Check("V-tilted infiltration equations", "Validation/Infiltration/VTilted_Infiltration/run_vtilted_infiltration_validation_suite.m", "Validation/Infiltration/VTilted_Infiltration/Outputs/Validation/VTilted_Infiltration_Pass_Fail.csv", "full"),
    Check("V-tilted infiltration full-model dynamics", "Validation/Infiltration/VTilted_Infiltration/run_hydropol2d_vtilted_infiltration_cases.m", profile="full"),
    Check("evapotranspiration", "Validation/Evapotranspiration/Reference_ET_Extraction/run_vtilted_et_validation_suite.m", "Validation/Evapotranspiration/Reference_ET_Extraction/Outputs/Validation/VTilted_ET_Pass_Fail.csv", "fast"),
    Check("ET after infiltration", "Validation/Evapotranspiration/StepOrder_RainyCell/run_et_infiltration_order_validation.m", "Validation/Evapotranspiration/StepOrder_RainyCell/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("asynchronous groundwater", "Validation/Groundwater/AsyncRecharge_VTilted/run_hydropol2d_vtilted_groundwater_cases.m", "Validation/Groundwater/AsyncRecharge_VTilted/Outputs/Validation/VTilted_Groundwater_Pass_Fail.csv", "full"),
    Check("analytical groundwater hillslope", "Validation/Groundwater/Hillslope_Analytical/run_hillslope_analytical_validation.m", "Validation/Groundwater/Hillslope_Analytical/Outputs/Validation/Hillslope_Groundwater_Pass_Fail.csv", "fast"),
    Check("full momentum", "Validation/Hydrodynamics/FullMomentum/run_full_momentum_hydrodynamics_validation.m", "Validation/Hydrodynamics/FullMomentum/Outputs/Validation/FullMomentum_Hydrodynamics_Pass_Fail.csv", "full"),
    Check("local inertial and cellular automata", "Validation/Hydrodynamics/LocalInertial_CA/run_local_inertial_ca_hydrodynamics_validation.m", "Validation/Hydrodynamics/LocalInertial_CA/Outputs/Validation/LocalInertial_CA_Hydrodynamics_Pass_Fail.csv", "full"),
    Check("kinematic and diffusive routing", "Validation/Hydrodynamics/Diffusive_Kinematic/run_diffusive_kinematic_hydrodynamics_validation.m", "Validation/Hydrodynamics/Diffusive_Kinematic/Outputs/Validation/Diffusive_Kinematic_Hydrodynamics_Pass_Fail.csv", "full"),
    Check("non-breaking wave", "Validation/Hydrodynamics/NonBreakingWave/run_nonbreaking_wave_hydrodynamics_validation.m", "Validation/Hydrodynamics/NonBreakingWave/Outputs/Validation/NonBreakingWave_Hydrodynamics_Pass_Fail.csv", "full"),
    Check("reservoir rating curve", "Validation/Reservoir/RatingCurve_StorageDepletion/run_reservoir_rating_curve_validation.m", "Validation/Reservoir/RatingCurve_StorageDepletion/Outputs/Validation/Reservoir_RatingCurve_Pass_Fail.csv", "fast"),
    Check("reservoir releases in the solvers", "Validation/Reservoir/SolverExchange_MassConservation/run_reservoir_solver_exchange_check.m", "Validation/Reservoir/SolverExchange_MassConservation/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("urban drainage against the Python kernel", "Validation/UrbanDrainage/NodeLinkNetwork_PythonKernel/run_urban_drainage_check.m", "Validation/UrbanDrainage/NodeLinkNetwork_PythonKernel/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("urban drainage in a grid run", "Validation/UrbanDrainage/NodeLinkNetwork_PythonKernel/run_urban_drainage_grid_run.m", "Validation/UrbanDrainage/NodeLinkNetwork_PythonKernel/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("detention ponds against the Python kernel", "Validation/DetentionPonds/LevelPool_PythonParity/run_detention_ponds_kernel_check.m", "Validation/DetentionPonds/LevelPool_PythonParity/Outputs/Validation/Kernel_Pass_Fail.csv", "fast"),
    Check("detention ponds in full runs", "Validation/DetentionPonds/LevelPool_PythonParity/run_detention_ponds_check.m", "Validation/DetentionPonds/LevelPool_PythonParity/Outputs/Validation/Pass_Fail.csv", "full"),
    Check("green infrastructure vs the Python kernel", "Validation/GreenInfrastructure/Bioretention_Pavement_Storm/run_green_infrastructure_check.m", "Validation/GreenInfrastructure/Bioretention_Pavement_Storm/Outputs/Validation/Pass_Fail.csv", "full"),
    Check("inflow hydrograph boundary", "Validation/BoundaryConditions/InflowHydrograph_RectangularDomain/run_inflow_hydrograph_validation.m", "Validation/BoundaryConditions/InflowHydrograph_RectangularDomain/Outputs/Validation/InflowHydrograph_Boundary_Pass_Fail.csv", "fast"),
    Check("mesh module refusal", "Validation/Voronoi/ModuleRefusal/run_mesh_module_refusal_check.m", "Validation/Voronoi/ModuleRefusal/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh reservoirs, water quality and risk", "Validation/Voronoi/MeshModules/run_mesh_modules_check.m", "Validation/Voronoi/MeshModules/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("quadtree HRUs", "Validation/Voronoi/QuadtreeHRUs/run_quadtree_hru_check.m", "Validation/Voronoi/QuadtreeHRUs/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh snow", "Validation/Voronoi/MeshSnow/run_mesh_snow_check.m", "Validation/Voronoi/MeshSnow/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("west-face velocity", "Validation/Hydrodynamics/FaceVelocity_WestFace/run_west_face_velocity_check.m", "Validation/Hydrodynamics/FaceVelocity_WestFace/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("canopy potential and negative ET", "Validation/Evapotranspiration/CanopyPotential_NegativeET/run_canopy_potential_check.m", "Validation/Evapotranspiration/CanopyPotential_NegativeET/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("layer initial moisture", "Validation/Groundwater/LayerInitialTheta_PerviousFraction/run_layer_initial_theta_check.m", "Validation/Groundwater/LayerInitialTheta_PerviousFraction/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("lateral groundwater interval", "Validation/Groundwater/LateralUpdateInterval/run_lateral_update_interval_check.m", "Validation/Groundwater/LateralUpdateInterval/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("Boussinesq inner steps", "Validation/Groundwater/BoussinesqInnerSteps/run_boussinesq_inner_step_check.m", "Validation/Groundwater/BoussinesqInnerSteps/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh standing-water time step", "Validation/Voronoi/BatesStandingWater/run_mesh_bates_standing_water_check.m", "Validation/Voronoi/BatesStandingWater/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh soil layers", "Validation/Voronoi/MeshSoilLayers/run_mesh_soil_layers_check.m", "Validation/Voronoi/MeshSoilLayers/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh diffusive critical cap", "Validation/Voronoi/DiffusiveCriticalCap/run_diffusive_critical_cap_check.m", "Validation/Voronoi/DiffusiveCriticalCap/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh capillary pool", "Validation/Voronoi/MeshCapillaryPool/run_mesh_capillary_pool_check.m", "Validation/Voronoi/MeshCapillaryPool/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("quadtree rain maps", "Validation/Voronoi/QuadtreeRainMaps/run_quadtree_rain_maps_check.m", "Validation/Voronoi/QuadtreeRainMaps/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh rain gauges", "Validation/Voronoi/MeshRainGauges/run_mesh_rain_gauges_check.m", "Validation/Voronoi/MeshRainGauges/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh unassigned boundary edges", "Validation/Voronoi/FillUnassignedBoundary/run_fill_unassigned_boundary_check.m", "Validation/Voronoi/FillUnassignedBoundary/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh inflow and stage edges", "Validation/Voronoi/BoundaryInflowStage/run_boundary_inflow_stage_check.m", "Validation/Voronoi/BoundaryInflowStage/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("mesh channel outlets", "Validation/Voronoi/AutoChannelBoundary/run_auto_channel_boundary_check.m", "Validation/Voronoi/AutoChannelBoundary/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("LAI gaps", "Validation/Interception/LAIGaps/run_lai_gap_check.m", "Validation/Interception/LAIGaps/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("legacy groundwater settings", "Validation/Groundwater/LegacySettingsFromCase/run_legacy_groundwater_settings_check.m", "Validation/Groundwater/LegacySettingsFromCase/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("river availability, heat flux, single heads", "Validation/Groundwater/RiverAvailabilityHeatFlux/run_river_heat_flux_checks.m", "Validation/Groundwater/RiverAvailabilityHeatFlux/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("forcing time stamps", "Validation/BoundaryConditions/ForcingTimeStamps_StartOfInterval/run_forcing_time_stamp_check.m", "Validation/BoundaryConditions/ForcingTimeStamps_StartOfInterval/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("spatial rainfall", "Validation/SpatialRainfall/TinyRaster_TotalRainfall/run_spatial_rainfall_raster_validation.m", "Validation/SpatialRainfall/TinyRaster_TotalRainfall/Outputs/Validation/SpatialRainfall_Raster_Pass_Fail.csv", "fast"),
    Check("water quality", "Validation/WaterQuality/BuildUpWashOff_MassBalance/run_water_quality_washoff_validation.m", "Validation/WaterQuality/BuildUpWashOff_MassBalance/Outputs/Validation/WaterQuality_Washoff_Pass_Fail.csv", "fast"),
    Check("wash-off sub-steps", "Validation/WaterQuality/WashoffSubsteps_Python/run_washoff_substep_check.m", "Validation/WaterQuality/WashoffSubsteps_Python/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("human risk cell speed", "Validation/HumanRisk/CellCentreVelocity/run_risk_cell_velocity_check.m", "Validation/HumanRisk/CellCentreVelocity/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("human risk", "Validation/HumanRisk/DepthVelocity_Classification/run_human_risk_instability_validation.m", "Validation/HumanRisk/DepthVelocity_Classification/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("Neal (2012) simple channel", "Validation/Subgrid/Neal2012_SimpleStraightChannel/run_neal2012_simple_examples.m", "Validation/Subgrid/Neal2012_SimpleStraightChannel/Outputs/Validation/Pass_Fail.csv", "full"),
    Check("Neal (2012) composite steady channel", "Validation/Subgrid/Neal2012_CompositeChannel_100cms/run_neal_composite_channel_100cms.m", "Validation/Subgrid/Neal2012_CompositeChannel_100cms/Outputs/Validation/Pass_Fail.csv", "full"),
    Check("Neal (2012) composite Nash hydrograph", "Validation/Subgrid/Neal2012_CompositeChannel_100cms/run_neal_composite_channel_nash100.m", "Validation/Subgrid/Neal2012_CompositeChannel_100cms/Outputs/Validation/NashTransient/Pass_Fail.csv", "full"),
    Check("Neal (2012) staged overbank channel", "Validation/Subgrid/Neal2012_StagedOverbank_100m/run_neal_staged_overbank_100m.m", "Validation/Subgrid/Neal2012_StagedOverbank_100m/Outputs/Validation/Pass_Fail.csv", "full"),
    Check("Neal channel CFL time step", "Validation/Subgrid/Neal_CFL_Timestep/run_neal_cfl_timestep_check.m", "Validation/Subgrid/Neal_CFL_Timestep/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("Neal (2012) two-dimensional junction", "Validation/Subgrid/Neal2012_2D_CrossJunction/run_neal_2d_cross_junction_validation.m", "Validation/Subgrid/Neal2012_2D_CrossJunction/Outputs/Validation/Pass_Fail.csv", "full"),
    Check("D8 local-inertial kernels vs Python", "Validation/D8LocalInertial/VTilted_PythonParity/run_d8_local_inertial_check.m", "Validation/D8LocalInertial/VTilted_PythonParity/Outputs/Validation/Pass_Fail.csv", "fast"),
    Check("D8 local-inertial full model", "Validation/D8LocalInertial/VTilted_PythonParity/run_d8_full_model_check.m", "Validation/D8LocalInertial/VTilted_PythonParity/Outputs/Validation/FullModel/Pass_Fail.csv", "full"),
)


def matlab_quote(value: Path | str) -> str:
    return str(value).replace("'", "''")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--matlab",
        default=shutil.which("matlab"),
        help="MATLAB executable (default: matlab on PATH)",
    )
    parser.add_argument(
        "--profile",
        choices=("fast", "full"),
        default="full",
        help="fast excludes longer domain tests; full runs the release suite",
    )
    parser.add_argument("--keep-going", action="store_true", help="run remaining checks after a failure")
    return parser.parse_args()


def matlab_runtime_command(root: Path) -> str:
    root_q = matlab_quote(root)
    fn_q = matlab_quote(root / "HydroPol2D_Functions")
    return (
        "restoredefaultpath; "
        f"cd('{root_q}'); "
        f"addpath('{fn_q}','-begin'); "
        f"runtime=hydropol2d_add_runtime_paths('{root_q}'); "
        "assert(startsWith(which('GRIDobj'), runtime.topotoolbox_lite_root));"
    )


def read_pass_file(path: Path) -> tuple[int, int, list[str]]:
    """Return required passes, required failures, and diagnostic descriptions."""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        return 0, 1, ["empty pass/fail table"]

    required_passes = 0
    required_failures = 0
    diagnostics: list[str] = []
    for row in rows:
        case_id = row.get("case_id", "unnamed")
        status = row.get("status", "").strip().lower()
        report_ready = row.get("report_ready", "").strip().lower()
        is_required = report_ready in {"1", "true", "yes"}
        is_pass = status in {"pass", "passed"} or row.get("passed", "").strip().lower() in {"1", "true"}
        if is_required:
            required_passes += int(is_pass)
            required_failures += int(not is_pass)
        elif status and status not in {"pass", "passed"}:
            diagnostics.append(f"{case_id}: {status}")
    return required_passes, required_failures, diagnostics


def run_check(matlab: str, root: Path, check: Check) -> dict[str, str | int | float]:
    started = time.monotonic()
    if check.pass_file:
        # A pass file left by an earlier run must not count for this one.
        (root / check.pass_file).unlink(missing_ok=True)
    if not check.driver:
        expression = matlab_runtime_command(root)
    else:
        driver = root / check.driver
        expression = matlab_runtime_command(root) + f" run('{matlab_quote(driver)}');"

    process = subprocess.run(
        [matlab, "-batch", expression],
        cwd=root,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    elapsed_s = time.monotonic() - started
    result: dict[str, str | int | float] = {
        "check": check.name,
        "driver": check.driver or "bundled runtime smoke test",
        "exit_code": process.returncode,
        "elapsed_s": round(elapsed_s, 2),
        "required_passes": 0,
        "required_failures": 0,
        "diagnostics": "",
        "status": "failed" if process.returncode else "passed",
    }
    if not process.returncode and check.post:
        process = subprocess.run(
            [sys.executable, str(root / check.post)],
            cwd=root,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        result["exit_code"] = process.returncode
        result["elapsed_s"] = round(time.monotonic() - started, 2)
        result["status"] = "failed" if process.returncode else "passed"
    if process.returncode:
        result["diagnostics"] = process.stdout[-3000:].replace("\n", " | ")
        return result

    if check.pass_file:
        pass_file = root / check.pass_file
        if not pass_file.is_file():
            result["status"] = "failed"
            result["required_failures"] = 1
            result["diagnostics"] = f"missing {check.pass_file}"
            return result
        passes, failures, diagnostics = read_pass_file(pass_file)
        result["required_passes"] = passes
        result["required_failures"] = failures
        result["diagnostics"] = "; ".join(diagnostics)
        if failures:
            result["status"] = "failed"
        elif diagnostics:
            result["status"] = "passed_with_diagnostics"
    return result


def main() -> int:
    args = parse_args()
    if not args.matlab:
        print("ERROR: provide --matlab or add MATLAB to PATH", file=sys.stderr)
        return 2
    matlab = str(Path(args.matlab).expanduser())
    if not Path(matlab).is_file():
        print(f"ERROR: MATLAB executable not found: {matlab}", file=sys.stderr)
        return 2

    root = Path(__file__).resolve().parents[2]
    output_dir = root / "Validation" / "Release" / "Outputs"
    output_dir.mkdir(parents=True, exist_ok=True)

    selected = [check for check in CHECKS if args.profile == "full" or check.profile == "fast"]
    results: list[dict[str, str | int | float]] = []
    for index, check in enumerate(selected, start=1):
        print(f"[{index}/{len(selected)}] {check.name}", flush=True)
        result = run_check(matlab, root, check)
        results.append(result)
        print(f"  {result['status']} ({result['elapsed_s']} s)", flush=True)
        if result["status"] == "failed" and not args.keep_going:
            break

    fieldnames = ["check", "driver", "status", "exit_code", "elapsed_s", "required_passes", "required_failures", "diagnostics"]
    summary = output_dir / "Validation_Release_Summary.csv"
    with summary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    failed = [result for result in results if result["status"] == "failed"]
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    print(f"\nWrote {summary.relative_to(root)} at {stamp}")
    if failed:
        print(f"{len(failed)} release check(s) failed.", file=sys.stderr)
        return 1
    print(f"{len(results)} release checks completed successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
