%%% ========================================================================
%  [HydroPol2D_Main_While]
%  Developer: Marcus Nobrega, Ph.D.
%  Date: [04/06/2025]
% -------------------------------------------------------------------------
%  Purpose:
%      [This function combines all internal model functions to run HydroPol2D.]
%
%  Inputs:
%      - input1: [You can enter a workspace with your model pre-processed]
%
%  Outputs:
%      - output1: [You can save your workspace with the results of your model]
%
%  Notes:
%      [To proper run the dashboard, you need Matlab 2021 or higher]
% ========================================================================

% clear all
% load workspace_CG_event.mat
% load workspace_beaver_creek_correct.mat
% clear all
% load workspace_amazon_simple.mat
% clear all
% load workspace_beaver.mat
% load example_1.mat
% load test.mat
% load test_radar.mat
% load workspace_synthetic_all_cases
% load workspace_CG_event_subgrid_functions.mat
% flags.flag_overbanks = 1;
% clear all; load pune_90m_ABM.mat;
% clear all; load pune_30m_ABM.mat
% clear all
% load pune_30m_ABM.mat
% load workspace_pune_100yr.mat
% load pune_inflow_90m.mat
% load workspace_pune_15000cms_inflow.mat;
% load pune_90m.mat;
% flags.flag_ETP = 0;
% clc
% flag.flag_ETP = 0;
% clear all; load workspace_wetbeavercreek.mat;

% clear all
% load workspace_subgrid_90m.mat

% flags.flag_subgrid = 0;


%% ------------------------------------------------------------------------
% Routing model selector
% -------------------------------------------------------------------------
% Full momentum test:
%   flag_full_momentum = 1
%   all other routing solvers = 0
% -------------------------------------------------------------------------
if ~isfield(flags, 'flag_full_momentum') || isempty(flags.flag_full_momentum)
    flags.flag_full_momentum = 0;
end
if ~isfield(flags, 'flag_inertial') || isempty(flags.flag_inertial)
    flags.flag_inertial = 1;
end
if ~isfield(flags, 'flag_diffusive') || isempty(flags.flag_diffusive)
    flags.flag_diffusive = 0;
end
if ~isfield(flags, 'flag_kinematic') || isempty(flags.flag_kinematic)
    flags.flag_kinematic = 0;
end
if ~isfield(flags, 'flag_CA') || isempty(flags.flag_CA)
    flags.flag_CA = 0;
end

active_routing_flags = [flags.flag_full_momentum, flags.flag_inertial, ...
    flags.flag_diffusive, flags.flag_kinematic, flags.flag_CA] == 1;
if nnz(active_routing_flags) > 1
    error(['Exactly one routing formulation must be active. Set only one of ', ...
        'flag_full_momentum, flag_inertial, flag_diffusive, flag_kinematic, or flag_CA to 1.']);
end
if nnz(active_routing_flags) == 0
    flags.flag_inertial = 1;
end
if ~isfield(flags, 'flag_overbanks') || isempty(flags.flag_overbanks)
    flags.flag_overbanks = 0;
end
if ~isfield(flags, 'flag_urban_drainage') || isempty(flags.flag_urban_drainage)
    flags.flag_urban_drainage = 0;
end

% D8 local-inertial routing (D8_Local_Inertial_Model; hp2d_d8_setup builds
% D8_Properties and D8_States in preprocessing).
use_d8_local_inertial = isfield(flags, 'flag_d8_local_inertial') && ...
    flags.flag_d8_local_inertial == 1;
if use_d8_local_inertial && (~exist('D8_Properties', 'var') || ~exist('D8_States', 'var'))
    error('HydroPol2D:D8NotPrepared', ...
        'flag_d8_local_inertial = 1, but preprocessing did not build D8_Properties.');
end
if isfield(flags, 'flag_subgrid') && flags.flag_subgrid == 1
    if flags.flag_overbanks == 1
        if flags.flag_inertial ~= 1 || flags.flag_full_momentum == 1 || ...
                flags.flag_diffusive == 1 || flags.flag_kinematic == 1 || flags.flag_CA == 1
            error(['Neal 2012 channel-subgrid mode (flag_subgrid=1, flag_overbanks=1) ', ...
                'is supported only with the local-inertial solver.']);
        end
    else
        error(['Lookup-table subgrid is currently paused. Use ', ...
            'flag_subgrid=1 with flag_overbanks=1 for the Neal 2012 simple ', ...
            'channel-subgrid mode, or disable flag_subgrid.']);
    end
end

GW_Depth_check = BC_States.h_t - (elevation - Soil_Properties.Soil_Depth);
zwt_check = Soil_Properties.Soil_Depth - GW_Depth_check;

fprintf('Mean Soil_Depth = %.4f m\n', mean(Soil_Properties.Soil_Depth(:), 'omitnan'));
fprintf('Mean h_t        = %.4f m\n', mean(BC_States.h_t(:), 'omitnan'));
fprintf('Mean elevation  = %.4f m\n', mean(elevation(:), 'omitnan'));
fprintf('Mean zwt        = %.4f m\n', mean(zwt_check(:), 'omitnan'));
fprintf('Min zwt         = %.4f m\n', min(zwt_check(:), [], 'omitnan'));
fprintf('Max zwt         = %.4f m\n', max(zwt_check(:), [], 'omitnan'));
fprintf('Mean I_t        = %.4f mm\n', mean(Soil_Properties.I_t(:), 'omitnan'));

% Outlet type:
%   1 = normal-flow outlet
%   2 = critical-flow outlet
% outlet_type = 1;


if ~isfield(flags, 'flag_dashboard') || isempty(flags.flag_dashboard)
    flags.flag_dashboard = 0;
end
if ~isfield(running_control, 'report_every_percent') || ...
        isempty(running_control.report_every_percent)
    running_control.report_every_percent = 5;
end
zero_matrix = zeros(ny,nx); zero_matrix(idx_nan) = nan;
tic
k = 1; % time-step counter
C = 0; % initial infiltration capacity
t = running_control.min_time_step/60; % inital time
progress_percent = (t / running_control.routing_time) * 100;
saver_count = 1; % starts in 1 but the next pointer should be 2, this is auto fixed when t reach the next time aggregation.
update_spatial_BC;
Flooded_Area = 0; % initial flooded area
velocities.velocity_raster = 0; % initial velocity
Risk_Area = 0; % initial risk area
store = 1; % Index for saving maps
t_previous = 0;
factor_time = 0;

running_control.max_time_step = min(running_control.record_time_hydrographs*60, running_control.max_time_step);
running_control.min_time_step = min(running_control.record_time_hydrographs*60, running_control.min_time_step);

max_dt = running_control.max_time_step;
ax.timer = minutes(double(gather(running_control.time_records(recording_parameters.actual_record_state)))) + date_begin;
ax.percentage = gather((t)/running_control.routing_time*100);

% %  DELETE ALL OF THIS
% time_step = running_control.min_time_step/60; % time-step of the model in min
% flags.flag_dashboard = 1; % DELETE
% flags.flag_subgrid = 0; % DELETE
% flags.flag_baseflow = 0; % DELETE
% flags.flag_critical = 0; % DELETE
% flags.flag_spatial_rainfall = 0; % DELETE
% flags.flag_rainfall = 1;
% flags.flag_ETP = 0; % DELETE
% SubgridTables = [];  % DELETE

% %  DELETE ALL OF THIS
% %  Assuming the average of soil depth
% avg_soil_depth = nanmean(nanmean(Soil_Properties.Soil_Depth));
% avg_soil_depth = 1;
% Soil_Properties.Soil_Depth = avg_soil_depth;
% Soil_Properties.ksat_gw = 10*Soil_Properties.ksat_gw;

% Activate this to use an average soil depth
% Soil_Properties.Soil_Depth(Soil_Properties.Soil_Depth>=0) = avg_soil_depth;

% BC_States.z0 = elevation - Soil_Properties.Soil_Depth; % Bedrock elevation [m]
% BC_States.z0(idx_nan) = nan;

% Initial Conditions for the domain
% h_depth = 0.8; % [m]
% BC_States.z0 = elevation - avg_soil_depth;
% BC_States.z0(14:16,14:16) = BC_States.z0(14:16,14:16) - 0.5;
% BC_States.h_0 = BC_States.z0 + h_depth;
% BC_States.h_t = BC_States.h_0;

% BC_States.z0(Wshed_Properties.idx_rivers) = elevation(Wshed_Properties.idx_rivers) - 0.05;
% BC_States.h_t(Wshed_Properties.idx_rivers) = BC_States.z0(Wshed_Properties.idx_rivers) + 0.05;
% BC_States.h_0 = BC_States.h_t;
%
% % Soil_Properties.ksat = 10000*Soil_Properties.ksat; % DELETE
% % Soil_Properties.ksat_gw = 10000*Soil_Properties.ksat_gw; % DELETE
% % Activate this to ensure very shallow depth in rivers
% % Soil_Properties.Soil_Depth(Wshed_Properties.idx_rivers) = 1; % m


% Close all figures
close all force;

% Find and delete all app windows (AppDesigner uifigures)
appWindows = findall(groot, 'Type', 'Figure', 'Tag', 'AppWindow');
delete(appWindows);

% Optionally clear memory/workspace
% clear all; clc;

try
    Subgrid_Properties;
catch
    Subgrid_Properties = [];
end
% Subgrid_Properties = [];
%
roughness_squared = LULC_Properties.roughness.^2;
%

%% ------------------------------------------------------------------------
% Full momentum / routing compatibility guards
% -------------------------------------------------------------------------
% These guards make the main loop robust when the selected solver does not
% need subgrid-channel memory, or when a workspace was created before these
% variables existed.
% -------------------------------------------------------------------------
if ~exist('SubgridTables','var') || isempty(SubgridTables)
    SubgridTables = [];
end

if ~exist('Qc','var')  || isempty(Qc);  Qc  = 0; end
if ~exist('Qf','var')  || isempty(Qf);  Qf  = 0; end
if ~exist('Qci','var') || isempty(Qci); Qci = 0; end
if ~exist('Qfi','var') || isempty(Qfi); Qfi = 0; end

if ~exist('C_a','var') || isempty(C_a)
    C_a = Wshed_Properties.Resolution^2;
end

%% ------------------------------------------------------------------------
% Routing-memory initialization
% -------------------------------------------------------------------------
% For local inertial / diffusive / kinematic:
%   outflow_bates(:,:,1:3) = [x-face flux, y-face flux, outlet sink]
%
% For SFINCS lookup-subgrid local inertial:
%   outflow_bates(:,:,1:3) = [x-face flux, y-face flux, outlet sink]
%   outflow_bates(:,:,4:5) = kfuv wet-state memory for x/y faces
%   outflow_bates(:,:,6)   = previous cell water level zs0 [m]
%   outflow_bates(:,:,7)   = zsderv wiggle-suppression memory [m]
%   outflow_bates(:,:,8)   = boundary uvmean memory [m2/s]
%   outflow_bates(:,:,9)   = cell storage volume z_volume [m3]
%
% For full momentum:
%   outflow_bates(:,:,1) = x-face flux [mm/h]
%   outflow_bates(:,:,2) = y-face flux [mm/h]
%   outflow_bates(:,:,3) = outlet sink [mm/h]
%   outflow_bates(:,:,4) = hu [m2/s]
%   outflow_bates(:,:,5) = hv [m2/s]
% -------------------------------------------------------------------------

if ~exist('outflow_bates','var') || isempty(outflow_bates)

    if flags.flag_subgrid == 1 && flags.flag_inertial == 1
        outflow_bates = zeros(ny,nx,9,'like',depths.d_t);
    elseif flags.flag_full_momentum == 1
        outflow_bates = zeros(ny,nx,5,'like',depths.d_t);
    else
        outflow_bates = zeros(ny,nx,3,'like',depths.d_t);
    end

else

    % Expand routing memory when a solver needs additional state pages.
    if flags.flag_subgrid == 1 && flags.flag_inertial == 1 && size(outflow_bates,3) < 9

        outflow_old = outflow_bates;

        outflow_bates = zeros(ny,nx,9,'like',depths.d_t);
        outflow_bates(:,:,1:size(outflow_old,3)) = outflow_old;

    elseif flags.flag_full_momentum == 1 && size(outflow_bates,3) < 5

        outflow_old = outflow_bates;

        outflow_bates = zeros(ny,nx,5,'like',depths.d_t);
        outflow_bates(:,:,1:size(outflow_old,3)) = outflow_old;

    end

end

% Initial System Storage
S_c = nansum(nansum(Wshed_Properties.Resolution^2.*Hydro_States.S/1000)); % Canopy

if flags.flag_subgrid == 1 && flags.flag_overbanks ~= 1 && ...
        ~isempty(SubgridTables) && isfield(SubgridTables, 'sfincs_exact') && SubgridTables.sfincs_exact
    eta_storage = SubgridTables.z_zmin + max(depths.d_t ./ 1000, 0);
    S_p = nansum(nansum(hp2d_sfincs_cell_volume_from_zs(SubgridTables, eta_storage)));
elseif flags.flag_subgrid == 1 && flags.flag_overbanks == 1
    S_p = nansum(nansum((Wshed_Properties.Resolution - Wshed_Properties.River_Width).*Wshed_Properties.Resolution.*max((depths.d_t/1000 - Wshed_Properties.River_Depth),0))) + ...
        nansum(nansum(Wshed_Properties.Resolution.*Wshed_Properties.River_Width.*depths.d_t/1000));
else
    S_p = nansum(nansum(Wshed_Properties.Resolution^2.*depths.d_t/1000));
end

S_UZ = nansum(nansum(Wshed_Properties.Resolution^2.*Soil_Properties.I_t/1000)); % UZ storage
S_GW = nansum(nansum(Wshed_Properties.Resolution^2.*Soil_Properties.Sy.*(BC_States.h_t - (Elevation_Properties.elevation_cell - Soil_Properties.Soil_Depth)))); % GW Storage
if isfield(flags, 'flag_layered_subsurface') && flags.flag_layered_subsurface == 1 && ...
        exist('Subsurface', 'var') && isstruct(Subsurface)
    % Layered column: unsaturated slot water plus the saturated part below the table.
    S_UZ = Wshed_Properties.Resolution^2*sum(hp2d_column_storage_mm(Subsurface.column, ...
        BC_States.h_t(:), Subsurface.water_mm), 'omitnan')/1000;
    S_GW = 0;
end
if flags.flag_snow_modeling == 1
    S_SWE = nansum(nansum(Wshed_Properties.Resolution^2.*Snow_Properties.SWE_t/1000)); % Snow water equivalent
else
    S_SWE = 0;
end
if isfield(flags, 'flag_deep_aquifer') && flags.flag_deep_aquifer == 1 && ...
        isfield(BC_States, 'deep_aquifer_initial_storage_m3')
    S_GW = S_GW + sum(BC_States.deep_aquifer_initial_storage_m3(:), 'omitnan');
end
if isfield(flags, 'flag_urban_drainage') && flags.flag_urban_drainage == 1
    % Water in the drainage nodes and pipes is storage (counted with the surface).
    S_p = S_p + sum(Drainage_States.State.node_volume_m3);
end
% Green-infrastructure compartments (surface, media and gravel water).
S_GI = 0;
if isfield(flags, 'flag_green_infrastructure') && flags.flag_green_infrastructure == 1
    S_GI = sum(GI_States.surface_m3) + sum(GI_States.media_m3) + sum(GI_States.gravel_m3);
end
S_prev = S_c + S_p + S_UZ + S_GW + S_SWE + S_GI;

% Detention ponds (flag_detention_ponds): their level-pool storage is a store, and the
% local-inertial solver sees each pond cell as a wall (a pond cell is not surface).
if ~exist('Detention_Ponds', 'var')
    Detention_Ponds = [];
end
use_detention_ponds = isfield(flags, 'flag_detention_ponds') && flags.flag_detention_ponds == 1;
detention_ponds_coupled = use_detention_ponds;   % Hydrological_Model checks it
routing_elevation = Elevation_Properties.elevation_cell;
if use_detention_ponds
    S_prev = S_prev + sum(Detention_Ponds.storage_m3);
    routing_elevation(Detention_Ponds.mask) = Detention_Ponds.wall_elevation_m;
end

% Optional non-intrusive, event-scale water-balance ledger. It is disabled
% for ordinary runs and does not modify the routing or hydrologic state.
track_system_mass = isfield(running_control, 'flag_system_mass_ledger') && ...
    logical(running_control.flag_system_mass_ledger);
if track_system_mass
    system_mass_ledger = struct( ...
        'initial_storage_m3', S_prev, ...
        'previous_storage_m3', S_prev, ...
        'final_storage_m3', S_prev, ...
        'cumulative_precipitation_m3', 0, ...
        'cumulative_boundary_inflow_m3', 0, ...
        'cumulative_prescribed_recharge_m3', 0, ...
        'cumulative_canopy_evaporation_m3', 0, ...
        'cumulative_etr_m3', 0, ...
        'cumulative_open_water_evaporation_m3', 0, ...
        'cumulative_snow_sublimation_m3', 0, ...
        'cumulative_outlet_m3', 0, ...
        'cumulative_residual_m3', 0, ...
        'step_count', 0);
end

% Initial Activation
if flags.flag_CA ~= 1
    outflow_prev = outflow_bates;
end
catch_index = 1;


if flags.flag_obs_gauges ~= 1
    if isempty(extra_parameters.gauges)
        gauges = [];
    end
else
    extra_parameters = gauges;
    extra_parameters.labels_observed_string = [];
end


% if DEM_raster.georef.SpatialRef.ProjectedCRS.Name ~= "WGS 84 / Pseudo-Mercator"
%     flags.flag_dashboard = 0; % Deactivating Dashboard
% end

if flags.flag_dashboard == 1
    ax.flags = flags;
    ax = HydroPol2D_running_dashboard(ax,Maps, zeros(size(DEM_raster.Z)), DEM_raster,gauges,BC_States,time_step,Wshed_Properties.Resolution,1,1,C_a);
end

%% ------------------------------------------------------------------------
% User-controlled reporting / console-print frequency
% This DOES NOT affect save_output_maps; it only affects screen printing
% -------------------------------------------------------------------------
if ~isfield(running_control,'report_every_percent') || isempty(running_control.report_every_percent)
    running_control.report_every_percent = 1;   % default = print every 1% of simulation
end

running_control.report_every_percent = max(running_control.report_every_percent, eps);
next_report_percent = running_control.report_every_percent;

run_progress_path = strtrim(getenv('HYDROPOL_PROGRESS_FILE'));
run_metrics_path = strtrim(getenv('HYDROPOL_METRICS_FILE'));
next_monitor_percent = 1;
run_monitor_timer = tic;

%% ------------------------------------------------------------------------
% Cumulative mass-balance diagnostics
% errors = [Interception, Snow, ET/ETR, Infiltration, Groundwater] in m3
% -------------------------------------------------------------------------
cum_errors_m3 = zeros(1,5);   % cumulative signed module errors [m3]

module_names = { ...
    'Interception Module', ...
    'Snow Module', ...
    'Evaporation / Evapotranspiration Module', ...
    'Infiltration Module', ...
    'Groundwater Module'};


%% ------------------------------------------------------------------------
% Preallocate flow-rate work arrays once (reuse every iteration)
% -------------------------------------------------------------------------
if flags.flag_GPU == 1
    zero2D = gpuArray(zeros(ny,nx,'like',depths.d_t));
else
    zero2D = zeros(ny,nx,'like',depths.d_t);
end

% Outflows
flow_rate.qout_left_t  = zero2D;
flow_rate.qout_right_t = zero2D;
flow_rate.qout_up_t    = zero2D;
flow_rate.qout_down_t  = zero2D;
flow_rate.qin_t        = zero2D;


% Diagonal flows only if D8 is used
if flags.flag_D8 == 1
    flow_rate.qout_ne_t = zero2D;
    flow_rate.qout_se_t = zero2D;
    flow_rate.qout_sw_t = zero2D;
    flow_rate.qout_nw_t = zero2D;

end

%% ------------------------------------------------------------------------
% Preallocate mass-balance report history
% -------------------------------------------------------------------------
n_reports_est = ceil(100 / running_control.report_every_percent) + 10;

mass_balance_history.time_h        = zeros(n_reports_est,1);
mass_balance_history.errors_m3     = zeros(n_reports_est,5);
mass_balance_history.errors_mm_h   = zeros(n_reports_est,5);
mass_balance_history.cum_errors_m3 = zeros(n_reports_est,5);
mass_balance_history.cum_errors_mm = zeros(n_reports_est,5);
mass_balance_history.count         = 0;
if track_system_mass
    mass_balance_history.system_step_residual_m3 = zeros(n_reports_est,1);
    mass_balance_history.cumulative_system_residual_m3 = zeros(n_reports_est,1);
    mass_balance_history.cumulative_system_input_m3 = zeros(n_reports_est,1);
end

%% ------------------------------------------------------------------------
% Full momentum conservative memory
% -------------------------------------------------------------------------
% hux_prev = hu [m2/s]
% huy_prev = hv [m2/s]
%
% These are the cell-centered conservative momentum states used by
% Full_Momentum_Model_D4.
%
% IMPORTANT:
%   They must persist from one accepted time step to the next.
%   They play the same role as outflow_prev in the local inertial model.
% -------------------------------------------------------------------------

if flags.flag_full_momentum == 1

    hux_prev = zeros(ny,nx,'like',depths.d_t);
    huy_prev = zeros(ny,nx,'like',depths.d_t);

    hux_prev(idx_nan) = 0;
    huy_prev(idx_nan) = 0;

end

%% ------------------------------------------------------------------------
% Face-based outlet preprocessing for full momentum
% -------------------------------------------------------------------------
% outlet_index is treated as a CANDIDATE outlet mask.
% The function activates only faces where local topography descends outward.
% Option A = only one outlet face per cell.
% -------------------------------------------------------------------------

if flags.flag_full_momentum == 1

    Outlet_Properties = define_outlet_faces_steepest_descent( ...
        Elevation_Properties.elevation_cell, ...
        idx_nan, ...
        Wshed_Properties.Resolution, ...
        'CandidateMask', outlet_index, ...
        'MinSlope', 1.0e-6, ...
        'TieTolerance', 1.0e-12, ...
        'TiePriority', {'right','left','up','down'});

else

    Outlet_Properties = [];

end

%% #################### Main Loop (HydroPol2D)  ################ %

while t <= (running_control.routing_time + running_control.min_time_step/60) % Running up to the end of the simulation
    %tic
    try

        %% ------------------------------------------------------------
        % Save previous accepted hydraulic memory for rollback
        % -------------------------------------------------------------
        % Full momentum stores hu/hv inside outflow_bates(:,:,4:5).
        % If the step fails, we restore the last accepted outflow memory.
        % -------------------------------------------------------------
        if flags.flag_full_momentum == 1
            outflow_prev_before_step  = outflow_prev;
            outflow_bates_before_step = outflow_bates;
        end
        if isfield(Soil_Properties, 'Layers') && isstruct(Soil_Properties.Layers)
            Soil_Layers_before_step = Soil_Properties.Layers;
        end
        if exist('GW_States', 'var') && isstruct(GW_States)
            GW_States_before_step = GW_States;
        end
        head_before_step = BC_States.h_t;
        if flags.flag_urban_drainage == 1
            Drainage_States_before_step = Drainage_States;
        end
        if use_detention_ponds
            Detention_Ponds_before_step = Detention_Ponds;
            % Rain, open-water evaporation and bottom seepage of the ponds, before
            % the vertical step (as in HydroPol2D-Python).
            Detention_Ponds = hp2d_detention_ponds_forcing_step(Detention_Ponds, ...
                BC_States.delta_p_agg, Hydro_States.Ep, flags, time_step);
        end
        if exist('Subsurface', 'var') && isstruct(Subsurface)
            Subsurface_water_before_step = Subsurface.water_mm;
        end
        if use_d8_local_inertial
            D8_States_before_step = D8_States;
        end
        if exist('GI_States', 'var') && isstruct(GI_States)
            GI_States_before_step = GI_States;
        end
        % -------------- Hydrological Model --------------- %
        Hydrological_Model; % Runs the interception + infiltration + GW routing model



        % Preallocating cels for Cellular Automata
        if flags.flag_D8 == 1 && flags.flag_diffusive == 1
            %%%% WATER DEPTHS %%%
            depths.d_left_cell = [zeros(ny,1),depths.d_tot(:,1:(nx-1))]; depths.d_right_cell = [depths.d_tot(:,(2:(nx))) zeros(ny,1)]; depths.d_up_cell = [zeros(1,nx) ; depths.d_tot(1:(ny-1),:)]; depths.d_down_cell = [depths.d_tot(2:(ny),:) ; zeros(1,nx)];
            if flags.flag_D8 == 1
                % Simulate with D-8 flow direction
                % --- Adding NE, SE, SW, NW --- %
                depths.d_NE_t(2:(ny),1:(nx-1)) = depths.d_tot(1:(ny-1),2:nx); depths.d_SE_t(1:(ny-1),1:(nx-1)) = depths.d_tot(2:ny,2:nx); depths.d_SW_t(1:(ny-1),2:(nx)) = depths.d_tot(2:(ny),1:(nx-1)); depths.d_NW_t(2:ny,2:nx) = depths.d_tot(1:(ny-1),1:(nx-1)); % OK
            else
                % Simulate with D-4 flow direction
                % Everything already calculated
            end
        end
        %
        %% Flood Routing (Cellular Automata or Fully Hydrodynamic Model)

        if flags.flag_D8 == 1 % D-8
            if flags.flag_inertial ~= 1
                [flow_rate.qout_left_t,flow_rate.qout_right_t,flow_rate.qout_up_t,flow_rate.qout_down_t,outlet_states.outlet_flow,flow_rate.qout_ne_t,flow_rate.qout_se_t,flow_rate.qout_sw_t,flow_rate.qout_nw_t,depths.d_t,CA_States.I_tot_end_cell] = ...
                    CA_Routing_8D(Reservoir_Data.x_index,Reservoir_Data.y_index,Reservoir_Data.k1,Reservoir_Data.h1,Reservoir_Data.k2,Reservoir_Data.k3,Reservoir_Data.h2,Reservoir_Data.k4,Reservoir_Data.y_ds1_index,Reservoir_Data.x_ds1_index,Reservoir_Data.y_ds2_index,Reservoir_Data.x_ds2_index,...
                    flags.flag_reservoir,Elevation_Properties.elevation_cell,...
                    depths.d_tot,LULC_Properties.roughness,Wshed_Properties.cell_area,time_step,LULC_Properties.h_0,Wshed_Properties.Resolution,CA_States.I_tot_end_cell,outlet_index,outlet_type,slope_outlet,Wshed_Properties.row_outlet,Wshed_Properties.col_outlet,idx_nan,flags.flag_critical,CA_States.depth_tolerance);
            else
                % -------------------- Local Inertial Formulation ----------------%
                % Still has to code the 8D version of the local inertial
                % formulation
                [flow_rate.qout_left_t,flow_rate.qout_right_t,flow_rate.qout_up_t,flow_rate.qout_down_t,outlet_states.outlet_flow,flow_rate.qout_ne_t,flow_rate.qout_se_t,flow_rate.qout_sw_t,flow_rate.qout_nw_t,depths.d_t,CA_States.I_tot_end_cell,outflow_bates,Hf] = ...
                    Bates_Inertial_8D(Reservoir_Data.x_index,Reservoir_Data.y_index,Reservoir_Data.k1,Reservoir_Data.h1,Reservoir_Data.k2,Reservoir_Data.k3,Reservoir_Data.h2,Reservoir_Data.k4,Reservoir_Data.y_ds1_index,Reservoir_Data.x_ds1_index,Reservoir_Data.y_ds2_index,Reservoir_Data.x_ds2_index,...
                    flags.flag_reservoir,Elevation_Properties.elevation_cell,...
                    depths.d_tot, depths.d_p,LULC_Properties.roughness,Wshed_Properties.cell_area,time_step,Wshed_Properties.Resolution,outlet_index,outlet_type,slope_outlet,Wshed_Properties.row_outlet,Wshed_Properties.col_outlet,CA_States.depth_tolerance,outflow_prev,idx_nan,flags.flag_critical);
            end
        else % 4-D
            % CA
            if flags.flag_inertial ~= 1 && flags.flag_CA == 1
                [flow_rate.qout_left_t,flow_rate.qout_right_t,flow_rate.qout_up_t,flow_rate.qout_down_t,outlet_states.outlet_flow,depths.d_t,CA_States.I_tot_end_cell] = ...
                    CA_Routing(Reservoir_Data.x_index,Reservoir_Data.y_index,Reservoir_Data.k1,Reservoir_Data.h1,Reservoir_Data.k2,Reservoir_Data.k3,Reservoir_Data.h2,Reservoir_Data.k4,Reservoir_Data.y_ds1_index,Reservoir_Data.x_ds1_index,Reservoir_Data.y_ds2_index,Reservoir_Data.x_ds2_index,...
                    flags.flag_reservoir,Elevation_Properties.elevation_cell,...
                    depths.d_tot,LULC_Properties.roughness,Wshed_Properties.cell_area,time_step,LULC_Properties.h_0,Wshed_Properties.Resolution,CA_States.I_tot_end_cell,outlet_index,outlet_type,slope_outlet,Wshed_Properties.row_outlet,Wshed_Properties.col_outlet,idx_nan,flags.flag_critical);
            else
                if flags.flag_diffusive == 1
                    % --------------------- Diffusive Wave Formulation -----%
                    [flow_rate.qout_left_t,flow_rate.qout_right_t,flow_rate.qout_up_t,flow_rate.qout_down_t,outlet_states.outlet_flow,depths.d_t,CA_States.I_tot_end_cell,outflow_bates,Hf,Qc,Qf,Qci,Qfi,C_a] = ...
                        Diffusive_Wave_Model_Implicit(flags.flag_numerical_scheme,Reservoir_Data.x_index,Reservoir_Data.y_index,Reservoir_Data.k1,Reservoir_Data.h1,Reservoir_Data.k2,Reservoir_Data.k3,Reservoir_Data.h2,Reservoir_Data.k4,Reservoir_Data.y_ds1_index,Reservoir_Data.x_ds1_index,Reservoir_Data.y_ds2_index,Reservoir_Data.x_ds2_index,...
                        flags.flag_reservoir,Elevation_Properties.elevation_cell,...
                        depths.d_tot, depths.d_p,LULC_Properties.roughness,Wshed_Properties.cell_area,time_step,Wshed_Properties.Resolution,outlet_index,outlet_type,slope_outlet,Wshed_Properties.row_outlet,Wshed_Properties.col_outlet,CA_States.depth_tolerance,outflow_prev,idx_nan,flags.flag_critical,flags.flag_subgrid,Wshed_Properties.Inbank_Manning,Wshed_Properties.Overbank_Manning,Wshed_Properties.River_Width, Wshed_Properties.River_Depth,Qc,Qf,Qci,Qfi,C_a);
                elseif flags.flag_kinematic == 1
                    % --------------------- Kinematic Wave Formulation -----%
                    [flow_rate.qout_left_t,flow_rate.qout_right_t,flow_rate.qout_up_t,flow_rate.qout_down_t,outlet_states.outlet_flow,depths.d_t,CA_States.I_tot_end_cell,outflow_bates,Hf,Qc,Qf,Qci,Qfi,C_a] = ...
                        Kinematic_Wave_Model(flags.flag_numerical_scheme,Reservoir_Data.x_index,Reservoir_Data.y_index,Reservoir_Data.k1,Reservoir_Data.h1,Reservoir_Data.k2,Reservoir_Data.k3,Reservoir_Data.h2,Reservoir_Data.k4,Reservoir_Data.y_ds1_index,Reservoir_Data.x_ds1_index,Reservoir_Data.y_ds2_index,Reservoir_Data.x_ds2_index,...
                        flags.flag_reservoir,Elevation_Properties.elevation_cell,...
                        depths.d_tot, depths.d_p,LULC_Properties.roughness,Wshed_Properties.cell_area,time_step,Wshed_Properties.Resolution,outlet_index,outlet_type,slope_outlet,Wshed_Properties.row_outlet,Wshed_Properties.col_outlet,CA_States.depth_tolerance,outflow_prev,idx_nan,flags.flag_critical,flags.flag_subgrid,Wshed_Properties.Inbank_Manning,Wshed_Properties.Overbank_Manning,Wshed_Properties.River_Width, Wshed_Properties.River_Depth,Qc,Qf,Qci,Qfi,C_a);
                elseif flags.flag_full_momentum == 1

                    % --------------------- Full Momentum Formulation --------------------- %
                    [flow_rate.qout_left_t, flow_rate.qout_right_t, ...
                        flow_rate.qout_up_t,   flow_rate.qout_down_t, ...
                        outlet_states.outlet_flow, depths.d_t, ...
                        CA_States.I_tot_end_cell, outflow_bates, Hf, ...
                        Qc, Qf, Qci, Qfi, C_a] = ...
                        Full_Momentum_Model_D4( ...
                        flags.flag_numerical_scheme, ...
                        Reservoir_Data.x_index, Reservoir_Data.y_index, ...
                        Reservoir_Data.k1, Reservoir_Data.h1, ...
                        Reservoir_Data.k2, Reservoir_Data.k3, ...
                        Reservoir_Data.h2, Reservoir_Data.k4, ...
                        Reservoir_Data.y_ds1_index, Reservoir_Data.x_ds1_index, ...
                        Reservoir_Data.y_ds2_index, Reservoir_Data.x_ds2_index, ...
                        flags.flag_reservoir, ...
                        Elevation_Properties.elevation_cell, ...
                        depths.d_tot, depths.d_p, ...
                        LULC_Properties.roughness, roughness_squared, ...
                        Wshed_Properties.cell_area, ...
                        time_step, ...
                        Wshed_Properties.Resolution, ...
                        outlet_index, outlet_type, slope_outlet, ...
                        Wshed_Properties.row_outlet, Wshed_Properties.col_outlet, ...
                        CA_States.depth_tolerance, ...
                        outflow_prev, ...
                        idx_nan, ...
                        flags.flag_critical, ...
                        flags.flag_subgrid, ...
                        Wshed_Properties.Inbank_Manning, ...
                        Wshed_Properties.Overbank_Manning, ...
                        Wshed_Properties.River_Width, ...
                        Wshed_Properties.River_Depth, ...
                        Qc, Qf, Qci, Qfi, C_a, ...
                        Subgrid_Properties, ...
                        flags.flag_overbanks, ...
                        flags.flag_inflow, ...
                        SubgridTables, ...
                        Outlet_Properties);

                    %% ------------------------------------------------------------
                    % Safety check: outlet sink should never be negative
                    %% ------------------------------------------------------------
                    if any(outlet_states.outlet_flow(:) < -1e-12)
                        error('Negative outlet_states.outlet_flow produced inside Full_Momentum_Model_D4.');
                    end

                    if size(outflow_bates,3) >= 3
                        if any(outflow_bates(:,:,3) < -1e-12, 'all')
                            error('Negative outflow_bates(:,:,3) produced inside Full_Momentum_Model_D4.');
                        end
                    end

                    outlet_states.outlet_flow = max(outlet_states.outlet_flow, 0);
                    outflow_bates(:,:,3) = max(outflow_bates(:,:,3), 0);

                    %% ------------------------------------------------------------
                    % Velocity diagnostics from full-momentum memory
                    %% ------------------------------------------------------------
                    h_now = max(depths.d_t/1000, 0);  % [m]

                    hu_now = outflow_bates(:,:,4);    % [m2/s]
                    hv_now = outflow_bates(:,:,5);    % [m2/s]

                    u_now = zeros(size(h_now), 'like', h_now);
                    v_now = zeros(size(h_now), 'like', h_now);

                    wet_now = h_now > max(CA_States.depth_tolerance/1000, 1e-8);

                    u_now(wet_now) = hu_now(wet_now) ./ h_now(wet_now);
                    v_now(wet_now) = hv_now(wet_now) ./ h_now(wet_now);

                    velocities.velocity_raster = sqrt(u_now.^2 + v_now.^2);
                    velocities.velocity_raster(idx_nan) = NaN;

                    vel_tmp = velocities.velocity_raster;
                    vel_tmp(~isfinite(vel_tmp)) = 0;
                    velocities.max_velocity = max(vel_tmp(:));


                else
                    % -------------------- Local Inertial Formulation ----------------%

                    if use_d8_local_inertial
                        % Wflow-style D8 links (river graph in a D4
                        % floodplain, or the full domain), as in
                        % HydroPol2D-Python.
                        [depths.d_t, outlet_states.outlet_flow, outflow_bates, Hf, ...
                            flow_rate.qout_left_t, flow_rate.qout_right_t, ...
                            flow_rate.qout_up_t, flow_rate.qout_down_t, D8_States] = ...
                            D8_Local_Inertial_Model(depths.d_tot, outflow_prev, D8_Properties, ...
                            D8_States, time_step, idx_nan, flags.flag_critical, ...
                            flags.flag_reservoir, Reservoir_Data);
                        CA_States.I_tot_end_cell = abs(sum(outflow_bates, 3)) * time_step / 60 ...
                            / 1000 * Wshed_Properties.cell_area; % [m3]

                    elseif flags.flag_subgrid == 1 && flags.flag_overbanks ~= 1
                        % New standalone paper-style shared-face subgrid solver
                        [flow_rate.qout_left_t,flow_rate.qout_right_t,flow_rate.qout_up_t,flow_rate.qout_down_t, ...
                            outlet_states.outlet_flow,depths.d_t,CA_States.I_tot_end_cell,outflow_bates,Hf, ...
                            Qc,Qf,Qci,Qfi,C_a,eta_t,V_t] = ...
                            Local_Inertial_Model_D4_Subgrid( ...
                            flags.flag_numerical_scheme, ...
                            Reservoir_Data.x_index,Reservoir_Data.y_index, ...
                            Reservoir_Data.k1,Reservoir_Data.h1,Reservoir_Data.k2,Reservoir_Data.k3, ...
                            Reservoir_Data.h2,Reservoir_Data.k4, ...
                            Reservoir_Data.y_ds1_index,Reservoir_Data.x_ds1_index, ...
                            Reservoir_Data.y_ds2_index,Reservoir_Data.x_ds2_index, ...
                            flags.flag_reservoir, ...
                            Elevation_Properties.elevation_cell, ...
                            depths.d_tot, depths.d_p, ...
                            LULC_Properties.roughness, roughness_squared, ...
                            Wshed_Properties.cell_area, time_step, Wshed_Properties.Resolution, ...
                            outlet_index, outlet_type, slope_outlet, ...
                            Wshed_Properties.row_outlet, Wshed_Properties.col_outlet, ...
                            CA_States.depth_tolerance, outflow_prev, idx_nan, ...
                            flags.flag_critical, Wshed_Properties.Inbank_Manning, Wshed_Properties.Overbank_Manning, ...
                            Wshed_Properties.River_Width, Wshed_Properties.River_Depth, ...
                            Qc, Qf, Qci, Qfi, C_a, ...
                            Subgrid_Properties, flags.flag_inflow, SubgridTables);

                    else
                        % -------------------- Local Inertial Formulation ----------------%
                        [flow_rate.qout_left_t,flow_rate.qout_right_t,flow_rate.qout_up_t,flow_rate.qout_down_t,outlet_states.outlet_flow,depths.d_t,CA_States.I_tot_end_cell,outflow_bates,Hf,Qc,Qf,Qci,Qfi,C_a] = ...
                            Local_Inertial_Model_D4( ...
                            flags.flag_numerical_scheme, ...
                            Reservoir_Data.x_index,Reservoir_Data.y_index, ...
                            Reservoir_Data.k1,Reservoir_Data.h1,Reservoir_Data.k2,Reservoir_Data.k3, ...
                            Reservoir_Data.h2,Reservoir_Data.k4, ...
                            Reservoir_Data.y_ds1_index,Reservoir_Data.x_ds1_index, ...
                            Reservoir_Data.y_ds2_index,Reservoir_Data.x_ds2_index, ...
                            flags.flag_reservoir, routing_elevation, ...
                            depths.d_tot, depths.d_p, ...
                            LULC_Properties.roughness, roughness_squared, ...
                            Wshed_Properties.cell_area, time_step, Wshed_Properties.Resolution, ...
                            outlet_index, outlet_type, slope_outlet, ...
                            Wshed_Properties.row_outlet, Wshed_Properties.col_outlet, ...
                            CA_States.depth_tolerance, outflow_prev, idx_nan, ...
                            flags.flag_critical, flags.flag_subgrid, ...
                            Wshed_Properties.Inbank_Manning, Wshed_Properties.Overbank_Manning, ...
                            Wshed_Properties.River_Width, Wshed_Properties.River_Depth, ...
                            Qc, Qf, Qci, Qfi, C_a, ...
                            Subgrid_Properties, flags.flag_overbanks, flags.flag_inflow, SubgridTables);

                    end

                end
            end
        end

        % Detention ponds: critical capture from the cells around each pond, then
        % its orifices, spillways and pumps (after the face fluxes, as in Python).
        if use_detention_ponds
            [Detention_Ponds, depths.d_t, outlet_states.outlet_flow] = ...
                hp2d_detention_ponds_exchange_step(Detention_Ponds, depths.d_t, ...
                outlet_states.outlet_flow, time_step * 60);
        end

        active_depths = depths.d_t(~idx_nan);
        if any(~isfinite(active_depths), 'all') || any(active_depths > 1e6, 'all')
            error('HydroPol2D:NumericalInstability', ...
                'Numerical instability detected: non-finite or >1000 m surface-water depth.');
        end

        % Green-infrastructure underdrain water that left the model this step
        % (Green_Infrastructure_Module) is outlet flow at its host cells.
        if isfield(flags, 'flag_green_infrastructure') && flags.flag_green_infrastructure == 1 && ...
                GI_States.step_total_external_m3 > 0
            gi_external_map = zeros(size(outlet_states.outlet_flow), 'like', outlet_states.outlet_flow);
            gi_external_map(Green_Infrastructure.host_cells) = GI_States.step_external_m3_host;
            outlet_states.outlet_flow = hp2d_reservoir_book_external(outlet_states.outlet_flow, ...
                gi_external_map, Wshed_Properties.cell_area, time_step*60);
            clear gi_external_map
        end

        %         zzz_time_tesk(k,1) = toc;
        %
        %         if k == 1000
        %             ttt = 1;
        %             profile off;
        %         end

        %% Outflows become inflows directly into qin_t (avoid extra full-size inflow arrays)
        flow_rate.qin_t(:) = 0;

        % Cardinal directions
        flow_rate.qin_t(:,2:nx)   = flow_rate.qin_t(:,2:nx)   + flow_rate.qout_right_t(:,1:nx-1);
        flow_rate.qin_t(:,1:nx-1) = flow_rate.qin_t(:,1:nx-1) + flow_rate.qout_left_t(:,2:nx);
        flow_rate.qin_t(2:ny,:)   = flow_rate.qin_t(2:ny,:)   + flow_rate.qout_down_t(1:ny-1,:);
        flow_rate.qin_t(1:ny-1,:) = flow_rate.qin_t(1:ny-1,:) + flow_rate.qout_up_t(2:ny,:);

        % Diagonal directions
        if flags.flag_D8 == 1
            flow_rate.qin_t(2:ny,1:nx-1)   = flow_rate.qin_t(2:ny,1:nx-1)   + flow_rate.qout_sw_t(1:ny-1,2:nx);
            flow_rate.qin_t(1:ny-1,1:nx-1) = flow_rate.qin_t(1:ny-1,1:nx-1) + flow_rate.qout_nw_t(2:ny,2:nx);
            flow_rate.qin_t(1:ny-1,2:nx)   = flow_rate.qin_t(1:ny-1,2:nx)   + flow_rate.qout_ne_t(2:ny,1:nx-1);
            flow_rate.qin_t(2:ny,2:nx)     = flow_rate.qin_t(2:ny,2:nx)     + flow_rate.qout_se_t(1:ny-1,1:nx-1);
        end

        % Keep only valid values
        %         flow_rate.qin_t(~isfinite(flow_rate.qin_t)) = 0;
        %         flow_rate.qin_t(idx3) = 0;

        % Including Source Terms (inflow hydrograph or water taken from the
        % domain)
        % flow_rate.qin_t = flow_rate.qin_t + BC_States.inflow/(time_step/60); % mm/h
        %         flow_rate.qin_t(~isfinite(flow_rate.qin_t)) = 0; % No flow at invalid cells
        %         flow_rate.qin_t(idx3) = 0; % No flow at these cells

        % Mass Balance Equation (outflow already taken)
        if flags.flag_CA == 1
            depths.d_t = depths.d_t + flow_rate.qin_t * time_step / 60;
        else
            % For inertial / diffusive / kinematic routing, mass balance is already
            % handled internally by the hydraulic solver.
        end

        % Urban drainage: inlet exchange, pipe flow and outfalls over this step,
        % after the surface routing (as in HydroPol2D-Python). Outfall water is
        % booked as outlet flow.
        if flags.flag_urban_drainage == 1
            [depths.d_t, outlet_states.outlet_flow, Drainage_States] = hp2d_urban_drainage_couple( ...
                depths.d_t, outlet_states.outlet_flow, Drainage_States, time_step * 60, ...
                Wshed_Properties.cell_area);
        end

        % Water Balance Error
        water_balance_error_volume = abs(sum(sum(depths.d_t(depths.d_t<0))))*Wshed_Properties.Resolution^2*0.001; % m3
        water_balance_error_mm = water_balance_error_volume/Wshed_Properties.drainage_area*1000; % mm

        %         if water_balance_error_volume > running_control.volume_error % We need to define better this parameter
        %             factor_time = 1;
        %             catch_index = catch_index + 5;
        %             error('Mass balance error too high.')
        %         else
        %             catch_index = 1;
        %             factor_time = factor_time + 1;
        %             running_control.max_time_step = min(running_control.max_time_step*(1+0.05*factor_time),max_dt);
        %         end
        % depths.d_t = max(depths.d_t,0);  % Taking away negative masses


        % ------ Water Quality Modeling ----- %
        % Water Quality Parameters for f(B(t))
        if flags.flag_waterquality == 1
            if flags.flag_D8 ~= 1
                [WQ_States.B_t,WQ_States.P_conc,Out_Conc,tmin_wq,tot_W_out,WQ_States.mass_lost,WQ_States.Tot_Washed] = build_up_wash_off(LULC_Properties.C_3,LULC_Properties.C_4,flow_rate.qout_left_t,flow_rate.qout_right_t,flow_rate.qout_up_t,flow_rate.qout_down_t,outlet_states.outlet_flow,WQ_States.B_t,time_step,nx,ny,Wshed_Properties.cell_area,outlet_index,idx_nan_5,flags.flag_wq_model,WQ_States.mass_lost,WQ_States.Tot_Washed,LULC_Properties.Bmin,LULC_Properties.Bmax,LULC_Properties.min_Bt,depths.d_t);
            else
                [WQ_States.B_t,WQ_States.P_conc,Out_Conc,tmin_wq,tot_W_out,WQ_States.mass_lost,WQ_States.Tot_Washed] = build_up_wash_off_8D(LULC_Properties.C_3,LULC_Properties.C_4,flow_rate.qout_left_t,flow_rate.qout_right_t,flow_rate.qout_up_t,flow_rate.qout_down_t,outlet_states.outlet_flow,flow_rate.qout_ne_t,flow_rate.qout_se_t,flow_rate.qout_sw_t,flow_rate.qout_nw_t,WQ_States.B_t,time_step,nx,ny,Wshed_Properties.cell_area,outlet_index,idx_nan_5,flags.flag_wq_model,WQ_States.mass_lost,WQ_States.Tot_Washed,LULC_Properties.Bmin,LULC_Properties.Bmax,LULC_Properties.min_Bt,depths.d_t);
            end
        end
        %%%% Checking Mass Balance
        if flags.flag_waterquality == 1
            if sum(sum(WQ_States.B_t(~isinf(WQ_States.B_t)))) > 1.2*initial_mass  % More than 5%
                error('Brutal instability in B(t). More than 20% difference')
            end
        end

        % Event-scale water balance is evaluated for every accepted step.
        % This is intentionally separate from the legacy progress report.
        if track_system_mass
            if exist('GW_States', 'var') && isstruct(GW_States)
                ledger_gw_states = GW_States;
            else
                ledger_gw_states = struct();
            end
            if flags.flag_urban_drainage == 1
                ledger_drainage = Drainage_States;
            else
                ledger_drainage = [];
            end
            if exist('GI_States', 'var') && isstruct(GI_States)
                ledger_gi_states = GI_States;
            else
                ledger_gi_states = [];
            end
            if exist('Subsurface', 'var') && isstruct(Subsurface)
                ledger_subsurface = Subsurface;
            else
                ledger_subsurface = [];
            end
            [system_mass_ledger, system_step_residual_m3] = hp2d_update_system_mass_ledger( ...
                system_mass_ledger, flags, BC_States, Hydro_States, Snow_Properties, ...
                Soil_Properties, ledger_gw_states, depths, outlet_states, ...
                Wshed_Properties, Elevation_Properties, time_step, C_a, SubgridTables, ...
                ledger_drainage, Detention_Ponds, ledger_gi_states, ledger_subsurface);
        end

        % Legacy water balance (mass_balance_check): every accepted step, with this
        % step's rain, outflow and time step (before refreshing_timestep and
        % update_spatial_BC change them). Run only at the progress reports, it
        % booked one step of fluxes per report against the whole storage change.
        mass_balance_check

        %% Refreshing Time-step
        running_control.pos_save = ceil((t*60)/running_control.time_step_change);
        running_control.time_save = (running_control.pos_save - 1)*running_control.time_step_change/60;
        running_control.delta_time_save = running_control.time_save - running_control.time_save_previous;
        running_control.time_save_previous = running_control.time_save;
        running_control.actual_record_timestep = ceil((t*60)/running_control.time_step_change);

        % Refreshing time-step script
        refreshing_timestep;

        %% Human Instability Calculations
        Human_Instability_Module

        %% Updating Boundary Conditions
        update_spatial_BC; % Updating rainfall and etr B.C.

        % Saving Plotting Values - Recording Time
        % Maps of Flood Depths, WSE and Pollutant Concentrations
        % --- Calculating EMC --- %
        if  flags.flag_automatic_calibration ~= 1
            if flags.flag_waterquality == 1
                outlet_step_volume_L = max(nansum(nansum(outlet_states.outlet_flow)) * Wshed_Properties.cell_area * time_step/60, 0);
                WQ_States.mass_outlet = max(WQ_States.mass_outlet + Out_Conc*outlet_step_volume_L,0); % mg
                WQ_States.vol_outlet = max(WQ_States.vol_outlet + outlet_step_volume_L,0); % L
            end
        end

        % Previous Time-step
        if k == 1
            t_previous = running_control.time_calculation_routing/60;
        else
            t_previous = t;
        end
        % Current time
        t_save = t + running_control.time_calculation_routing/60;

        % -------------------------------------------------------------------------
        % Simulation progress [%]
        % -------------------------------------------------------------------------
        progress_percent = (t / running_control.routing_time) * 100;

        if ~isempty(run_progress_path) && progress_percent >= next_monitor_percent
            elapsed_seconds = toc(run_monitor_timer);
            bounded_percent = min(max(progress_percent, 0), 100);
            if bounded_percent > 0
                eta_seconds = elapsed_seconds * (100 - bounded_percent) / bounded_percent;
            else
                eta_seconds = NaN;
            end
            run_monitor_values = struct( ...
                'stage', 'simulation', ...
                'simulated_minutes', min(t, running_control.routing_time), ...
                'total_minutes', running_control.routing_time, ...
                'percent', bounded_percent, ...
                'time_step_seconds', time_step * 60, ...
                'elapsed_seconds', elapsed_seconds, ...
                'eta_seconds', eta_seconds);
            hp2d_write_run_monitor(run_progress_path, run_metrics_path, ...
                run_monitor_values, false);
            next_monitor_percent = floor(bounded_percent) + 1;
        end

        %% Saving Output Maps

        save_output_maps;
        if use_detention_ponds && flags.flag_automatic_calibration ~= 1 && ...
                (k == 1 || recording_parameters.delta_record_hydrograph > 0)
            if k == 1
                pond_record = 1;
            else
                pond_record = recording_parameters.actual_record_hydrograph;
            end
            Detention_Ponds = hp2d_detention_ponds_record(Detention_Ponds, pond_record, t);
        end

        % Clearing stored values in-place (reuse memory)
        flow_rate.qout_left_t(:)  = 0;
        flow_rate.qout_right_t(:) = 0;
        flow_rate.qout_up_t(:)    = 0;
        flow_rate.qout_down_t(:)  = 0;
        flow_rate.qin_t(:)        = 0;

        if flags.flag_D8 == 1
            flow_rate.qout_ne_t(:) = 0;
            flow_rate.qout_se_t(:) = 0;
            flow_rate.qout_sw_t(:) = 0;
            flow_rate.qout_nw_t(:) = 0;
        end

        % Previous Depths and Moisture
        depths.d_p = depths.d_t;
        Soil_Properties.I_p = Soil_Properties.I_t;

        if flags.flag_inertial == 1 || flags.flag_full_momentum == 1 || ...
                flags.flag_diffusive == 1 || flags.flag_kinematic == 1

            outflow_prev = outflow_bates;

        end
        % Saving Results in time_observations - Only Valid for Calibration
        save_automatic_cabralition_outputs;

        % Refreshing Time-step
        t = running_control.time_calculation_routing/60 + t;
        % time_step_save(k,2) = running_control.time_calculation_routing;
        % time_step_save(k,1) = t;
        k = k + 1;

        % -------------------------------------------------------------------------
        % Simulation progress [%] based on updated time
        % -------------------------------------------------------------------------
        progress_percent = (t / running_control.routing_time) * 100;

        % -------------------------------------------------------------------------
        % Print diagnostics only every chosen % of simulation progress
        % This does NOT change saving logic; it only changes console printing
        % -------------------------------------------------------------------------
        do_report_now = false;
        if progress_percent >= next_report_percent || progress_percent >= 100
            do_report_now = true;
            next_report_percent = next_report_percent + running_control.report_every_percent;
        end

        if do_report_now

            if ~isempty(run_progress_path)
                elapsed_seconds = toc(run_monitor_timer);
                bounded_percent = min(max(progress_percent, 0), 100);
                eta_seconds = elapsed_seconds * (100 - bounded_percent) / max(bounded_percent, eps);
                step_minutes = max(t - t_previous, eps);
                rainfall_rate = gather_deep(BC_States.delta_p_agg) * 60 / step_minutes;
                valid_rain = rainfall_rate(~isnan(rainfall_rate));
                if isempty(valid_rain)
                    rainfall_mean_mm_h = 0;
                    rainfall_max_mm_h = 0;
                else
                    rainfall_mean_mm_h = mean(valid_rain, 'omitnan');
                    rainfall_max_mm_h = max(valid_rain, [], 'omitnan');
                end
                outlet_area_reporting = C_a;
                if flags.flag_subgrid == 1 && flags.flag_overbanks ~= 1
                    outlet_area_reporting = ones(size(C_a), 'like', C_a) .* Wshed_Properties.cell_area;
                    outlet_area_reporting(isnan(Elevation_Properties.elevation_cell)) = NaN;
                end
                outlet_discharge_m3_s = nansum(nansum( ...
                    outlet_states.outlet_flow .* outlet_area_reporting)) / 1000 / 3600;
                groundwater_depth = gather_deep(Elevation_Properties.elevation_cell - BC_States.h_t);
                run_monitor_values = struct( ...
                    'stage', 'simulation', ...
                    'simulated_minutes', min(t, running_control.routing_time), ...
                    'total_minutes', running_control.routing_time, ...
                    'percent', bounded_percent, ...
                    'time_step_seconds', time_step * 60, ...
                    'elapsed_seconds', elapsed_seconds, ...
                    'eta_seconds', eta_seconds, ...
                    'rainfall_mean_mm_h', rainfall_mean_mm_h, ...
                    'rainfall_max_mm_h', rainfall_max_mm_h, ...
                    'max_surface_depth_m', max(gather_deep(depths.d_t(:)), [], 'omitnan') / 1000, ...
                    'outlet_discharge_m3_s', gather_deep(outlet_discharge_m3_s), ...
                    'total_storage_m3', gather_deep(current_storage), ...
                    'mass_balance_error_m3', gather_deep(BC_States.cumulative_volume_error_m3), ...
                    'mean_groundwater_depth_m', mean(groundwater_depth(:), 'omitnan'));
                hp2d_write_run_monitor(run_progress_path, run_metrics_path, ...
                    run_monitor_values, true);
            end
            % surfmap(depths.d_t); pause(0.1)

            % ------------------------------------------------------------------------
            % Convert module mass-balance errors to catchment-equivalent diagnostics
            % -------------------------------------------------------------------------
            % errors is assumed to be:
            % [Interception, Snow, ET/ETR, Infiltration, Groundwater] in m3 for current step

            dt_h = max(time_step/60, eps);   % current step duration in hours

            % Current time-step error converted to equivalent depth over basin [mm]
            errors_mm_step = (errors ./ Wshed_Properties.drainage_area) * 1000;

            % Current time-step error expressed as rate over basin [mm/h]
            errors_mm_h = errors_mm_step ./ dt_h;

            % Update cumulative errors [m3]
            cum_errors_m3 = cum_errors_m3 + errors;

            % Cumulative equivalent depth over basin [mm]
            cum_errors_mm = (cum_errors_m3 ./ Wshed_Properties.drainage_area) * 1000;

            % Totals
            total_error_m3_current    = sum(errors);
            total_error_mm_h_current  = sum(errors_mm_h);
            total_error_mm_cumulative = sum(cum_errors_mm);
            total_error_m3_cumulative = sum(cum_errors_m3);

            % Save history for later diagnostics
            mass_balance_history.count = mass_balance_history.count + 1;
            ih = mass_balance_history.count;

            mass_balance_history.time_h(ih,1)         = t;
            mass_balance_history.errors_m3(ih,:)      = errors;
            mass_balance_history.errors_mm_h(ih,:)    = errors_mm_h;
            mass_balance_history.cum_errors_m3(ih,:)  = cum_errors_m3;
            mass_balance_history.cum_errors_mm(ih,:)  = cum_errors_mm;
            if track_system_mass
                mass_balance_history.system_step_residual_m3(ih,1) = system_step_residual_m3;
                mass_balance_history.cumulative_system_residual_m3(ih,1) = ...
                    system_mass_ledger.cumulative_residual_m3;
                mass_balance_history.cumulative_system_input_m3(ih,1) = ...
                    system_mass_ledger.cumulative_precipitation_m3 + ...
                    system_mass_ledger.cumulative_boundary_inflow_m3 + ...
                    system_mass_ledger.cumulative_prescribed_recharge_m3;
            end

            %             % Plotting Data
            %             if flags.flag_dashboard == 0
            %                 HydroPol2D_running_dashboard_plot( ...
            %                     Maps, velocities.velocity_raster, DEM_raster, gauges, BC_States, ...
            %                     time_step, Wshed_Properties.Resolution, C_a, k);
            %             end

            % Determine output based on water quality flag
            if flags.flag_waterquality == 1
                perc_duremain_tsec_dtmm_infmmhr_CmgL_dtmWQ_VolErrorm3 = [
                    (t) / running_control.routing_time * 100, ... % Percent completed
                    (toc / ((t) / running_control.routing_time) - toc) / 3600, ... % Time remaining (hours)
                    time_step * 60, ... % Time step in seconds
                    max(max(depths.d_t(~isinf(depths.d_t)))), ... % Max depth [mm in your internal storage]
                    max(max(Hydro_States.f)), ... % Max Infiltration Rate
                    max(max(WQ_States.P_conc)), ... % Max Water Quality Pollutant concentration
                    BC_States.cumulative_volume_error_m3];  % Cumulative volume error [m3]

                % Print formatted output for water quality
                fprintf('==== Water Quality Stats ====\n');
                fprintf('Percentage Complete: %.2f%%\n', perc_duremain_tsec_dtmm_infmmhr_CmgL_dtmWQ_VolErrorm3(1));
                fprintf('Time Remaining: %.2f hours\n', perc_duremain_tsec_dtmm_infmmhr_CmgL_dtmWQ_VolErrorm3(2));
                fprintf('Time Step Duration: %.0f seconds\n', perc_duremain_tsec_dtmm_infmmhr_CmgL_dtmWQ_VolErrorm3(3));
                fprintf('Max Depth: %.2f m\n', perc_duremain_tsec_dtmm_infmmhr_CmgL_dtmWQ_VolErrorm3(4));
                fprintf('Max Inf. Rate: %.2f mm/h\n', perc_duremain_tsec_dtmm_infmmhr_CmgL_dtmWQ_VolErrorm3(5));
                fprintf('Max Water Quality Concentration: %.2e Cmg/L\n', perc_duremain_tsec_dtmm_infmmhr_CmgL_dtmWQ_VolErrorm3(6));
                fprintf('Volume Error: %.3f m³ (cumulative, %.2e of the inflow)\n', ...
                    perc_duremain_tsec_dtmm_infmmhr_CmgL_dtmWQ_VolErrorm3(7), ...
                    perc_duremain_tsec_dtmm_infmmhr_CmgL_dtmWQ_VolErrorm3(7) / max(BC_States.inflow_volume, eps));
            else
                perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3 = [
                    (t) / running_control.routing_time * 100, ... % Percentage complete
                    t / 60 / 24, ... % Time in days
                    (toc / ((t) / running_control.routing_time) - toc) / 3600, ... % Time remaining (hours)
                    time_step * 60, ... % Time step in seconds
                    1/1000 * max(max(depths.d_t(~isinf(depths.d_t)))), ... % Max depth [m]
                    max(max(Hydro_States.f)), ... % Max Inf Rate
                    velocities.max_velocity, ... % Max Velocity
                    BC_States.cumulative_volume_error_m3];  % Cumulative volume error [m3]

                % Print formatted output for general model stats
                fprintf('---- General Model Stats ----\n');
                fprintf('Percentage Complete: %.2f%%\n', perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3(1));
                fprintf('Time Elapsed: %.2f days\n', perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3(2));
                fprintf('Time Remaining: %.2f hours\n', perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3(3));
                fprintf('Time Step Duration: %.0f seconds\n', perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3(4));
                fprintf('Max Depth: %.2f m\n', perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3(5));
                fprintf('Max Inf Rate: %.2f mm/h\n', perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3(6));
                fprintf('Max Velocity: %.2f m/s\n', perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3(7));
                fprintf('Volume Error: %.3f m³ (cumulative, %.2e of the inflow)\n', ...
                    perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3(8), ...
                    perc_t_duremain_tsec_dtmm_infmmhr_CmgL_vel_VolErrorm3(8) / max(BC_States.inflow_volume, eps));
            end

            fprintf('\n==== Mass Balance Diagnostics Over Catchment ====\n');
            fprintf('Current time-step duration: %.4f h\n', dt_h);
            fprintf('Drainage area: %.4f m²\n', Wshed_Properties.drainage_area);
            fprintf('Negative-depth correction this step: %.4f mm\n\n', water_balance_error_mm);

            for ii = 1:numel(module_names)
                fprintf('%s\n', module_names{ii});
                fprintf('   Current error rate: %+12.4f mm/h\n', errors_mm_h(ii));
                fprintf('   Cumulative error:   %+12.4f mm\n',   cum_errors_mm(ii));
                fprintf('   Step error:         %+12.4f m³\n',   errors(ii));
                fprintf('   Cumulative error:   %+12.4f m³\n\n', cum_errors_m3(ii));
            end

            fprintf('TOTAL ACROSS MODULES\n');
            fprintf('   Current error rate: %+12.4f mm/h\n', total_error_mm_h_current);
            fprintf('   Cumulative error:   %+12.4f mm\n',   total_error_mm_cumulative);
            fprintf('   Step error:         %+12.4f m³\n',   total_error_m3_current);
            fprintf('   Cumulative error:   %+12.4f m³\n',   total_error_m3_cumulative);

            fprintf('\n');
            fprintf('===========================================\n');
            fprintf('End of Report at Time-Step %d\n', k);
            fprintf('===========================================\n\n');

        end

        % Water Quality Instability
        if tmin_wq < 0 || isnan(tmin_wq) || isinf(tmin_wq)
            error('Instability. in the Water Quality Model.')
        end



    catch ME % In case an error occurs in the model
        if strcmp(ME.identifier, 'HydroPol2D:UrbanDrainage')
            rethrow(ME);  % a drainage stability or sub-step failure stops the run
        end
        disp(ME.message)
        ME.stack.file
        ME.stack.line
        t = t - time_step; % Returning the time-step
        t_previous = t;
        wave_celerity = sqrt(9.81*(max(max(max(depths.d_tot/1000)),max(max(depths.d_p/1000))))); % Using d_p and d_tot
        max_vel = max(max(velocities.velocity_raster));
        catch_index = catch_index + 1;
        factor = 1/catch_index/running_control.factor_reduction;
        if flags.flag_adaptive_timestepping == 1
            new_timestep = factor*(min(Courant_Parameters.alfa_min*Wshed_Properties.Resolution./(wave_celerity))); % alpha of 0.4
        else
            new_timestep = factor*(min(Courant_Parameters.alfa_min*Wshed_Properties.Resolution./(max_vel+wave_celerity))); % alpha of 0.4
        end
        % dt_water_balance = min(min(depths.d_p/1000*Wshed_Properties.cell_area./(CA_States.I_tot_end_cell/(time_step*60)))); % sec
        dt_water_balance = new_timestep;
        new_timestep = min(new_timestep,dt_water_balance);
        if catch_index > 1
            running_control.max_time_step = min(new_timestep*1.5,running_control.max_time_step); % Assuming a smaller max time-step to avoid large integrations
        end
        new_timestep = min(new_timestep,running_control.max_time_step); % sec
        if isinf(new_timestep)
            new_timestep = running_control.min_time_step;
        end
        time_step = new_timestep/60; % min
        t = t + time_step;
        depths.d_t = depths.d_p;
        Soil_Properties.I_t = Soil_Properties.I_p;
        if exist('Soil_Layers_before_step','var') && ...
                isfield(Soil_Properties, 'Layers') && isstruct(Soil_Properties.Layers)
            Soil_Properties.Layers = Soil_Layers_before_step;
            Soil_Properties = sync_layered_soil_storage(Soil_Properties, idx_nan);
        end
        if exist('GW_States_before_step', 'var')
            GW_States = GW_States_before_step;
        end
        % The groundwater head is part of the step state: restore it as well.
        if exist('head_before_step', 'var')
            BC_States.h_t = head_before_step;
            BC_States.h_0 = head_before_step;
        end
        if exist('Drainage_States_before_step', 'var')
            Drainage_States = Drainage_States_before_step;
        end
        if exist('Subsurface_water_before_step', 'var') && exist('Subsurface', 'var') && isstruct(Subsurface)
            Subsurface.water_mm = Subsurface_water_before_step;
            Soil_Properties = hp2d_sync_layered_soil(Soil_Properties, Subsurface, BC_States.h_t, idx_nan);
        end
        % The D8 link discharges are part of the step state as well.
        if use_d8_local_inertial && exist('D8_States_before_step', 'var')
            D8_States = D8_States_before_step;
        end
        % Green infrastructure: its stores, and the gross forcing if the step
        % failed while the host share was in place.
        if exist('GI_States_before_step', 'var')
            GI_States = GI_States_before_step;
        end
        if exist('GI_Gross_Forcing', 'var') && isstruct(GI_Gross_Forcing)
            [BC_States, Hydro_States, LAI_raster, GI_Gross_Forcing] = ...
                hp2d_green_infrastructure_restore_forcing(BC_States, Hydro_States, LAI_raster, ...
                GI_Gross_Forcing);
        end

        %% ------------------------------------------------------------
        % Roll back full-momentum conservative memory after rejected step
        % -------------------------------------------------------------
        % If a step fails, hux_prev/huy_prev may already contain the rejected
        % momentum state returned by Full_Momentum_Model_D4_2. Restore the
        % last accepted state before retrying with a smaller time step.
        % -------------------------------------------------------------
        if flags.flag_full_momentum == 1
            hux_prev = hux_prev_before_step;
            huy_prev = huy_prev_before_step;

            hux_prev(idx_nan) = 0;
            huy_prev(idx_nan) = 0;
        end

        if flags.flag_baseflow == 1
            BC_States.h_t = BC_States.h_0;
        end
        % current_storage = previous_storage;
        if use_detention_ponds && exist('Detention_Ponds_before_step', 'var')
            Detention_Ponds = Detention_Ponds_before_step;
        end
        update_spatial_BC

    end
end

if use_detention_ponds
    pond_output_folder = '';
    if exist('Paths', 'var') && isstruct(Paths) && isfield(Paths, 'Tables')
        pond_output_folder = Paths.Tables;
    end
    Detention_Ponds = hp2d_detention_ponds_write_outputs(Detention_Ponds, pond_output_folder);
end

%% Trim preallocated mass-balance history
if isfield(mass_balance_history,'count')
    nkeep = mass_balance_history.count;
    mass_balance_history.time_h        = mass_balance_history.time_h(1:nkeep,:);
    mass_balance_history.errors_m3     = mass_balance_history.errors_m3(1:nkeep,:);
    mass_balance_history.errors_mm_h   = mass_balance_history.errors_mm_h(1:nkeep,:);
    mass_balance_history.cum_errors_m3 = mass_balance_history.cum_errors_m3(1:nkeep,:);
    mass_balance_history.cum_errors_mm = mass_balance_history.cum_errors_mm(1:nkeep,:);
    if track_system_mass
        mass_balance_history.system_step_residual_m3 = ...
            mass_balance_history.system_step_residual_m3(1:nkeep,:);
        mass_balance_history.cumulative_system_residual_m3 = ...
            mass_balance_history.cumulative_system_residual_m3(1:nkeep,:);
        mass_balance_history.cumulative_system_input_m3 = ...
            mass_balance_history.cumulative_system_input_m3(1:nkeep,:);
    end
end

% Saving the last modeled data
Maps.Hydro.d=Maps.Hydro.d(:,:,1:saver_count);
if isfield(Maps.Hydro, 'd8_channel_depth')
    Maps.Hydro.d8_channel_depth = Maps.Hydro.d8_channel_depth(:,:,1:saver_count);
end
if flags.flag_infiltration == 1
    Maps.Hydro.I_t=Maps.Hydro.I_t(:,:,1:saver_count);
end
if flags.flag_rainfall > 0 && flags.flag_spatial_rainfall == 1
    Maps.Hydro.spatial_rainfall_maps=Maps.Hydro.spatial_rainfall_maps(:,:,1:saver_count);
end
if flags.flag_human_instability == 1
    Maps.Hydro.risk=Maps.Hydro.risk(:,:,1:saver_count);
elseif flags.flag_human_instability == 2
elseif flags.flag_human_instability == 3
    Maps.Hydro.risk_cm = Maps.Hydro.risk_cm(:,:,1:saver_count);
    Maps.Hydro.risk_tm = Maps.Hydro.risk_tm(:,:,1:saver_count);
    Maps.Hydro.risk_am = Maps.Hydro.risk_am(:,:,1:saver_count);
    Maps.Hydro.risk_om = Maps.Hydro.risk_om(:,:,1:saver_count);
    Maps.Hydro.risk_cf = Maps.Hydro.risk_cf(:,:,1:saver_count);
    Maps.Hydro.risk_tf = Maps.Hydro.risk_tf(:,:,1:saver_count);
    Maps.Hydro.risk_af = Maps.Hydro.risk_af(:,:,1:saver_count);
    Maps.Hydro.risk_of = Maps.Hydro.risk_of(:,:,1:saver_count);
end

if flags.flag_ETP == 1
    Maps.Hydro.ETP_save=Maps.Hydro.ETP_save(:,:,1:saver_count);
end
if flags.flag_groundwater_modeling == 1 && isfield(Maps.Hydro,'GWdepth_save')
    % Preallocated only with flag_baseflow = 1; otherwise it holds the maps written.
    Maps.Hydro.GWdepth_save = Maps.Hydro.GWdepth_save(:,:,1:min(saver_count, size(Maps.Hydro.GWdepth_save,3)));
end
if isfield(Maps.Hydro,'DeepVadose_save') && size(Maps.Hydro.DeepVadose_save,3) >= saver_count
    Maps.Hydro.DeepVadose_save = Maps.Hydro.DeepVadose_save(:,:,1:saver_count);
end
if flags.flag_waterquality == 1
    Maps.WQ_States.Pol_Conc_Map=Maps.WQ_States.Pol_Conc_Map(:,:,1:saver_count);
    Maps.WQ_States.Pol_mass_map=Maps.WQ_States.Pol_mass_map(:,:,1:saver_count);
end
if isfield(flags, 'flag_green_infrastructure') && flags.flag_green_infrastructure == 1 && ...
        isfield(Maps.Hydro, 'GI_surface_depth_m')
    gi_pages = min(saver_count, size(Maps.Hydro.GI_surface_depth_m, 3));
    Maps.Hydro.GI_surface_depth_m = Maps.Hydro.GI_surface_depth_m(:,:,1:gi_pages);
    Maps.Hydro.GI_media_saturation = Maps.Hydro.GI_media_saturation(:,:,1:gi_pages);
    Maps.Hydro.GI_gravel_fraction = Maps.Hydro.GI_gravel_fraction(:,:,1:gi_pages);
end
% Green-infrastructure facility series (HydroPol2D-Python's green_infrastructure_* outputs).
if isfield(flags, 'flag_green_infrastructure') && flags.flag_green_infrastructure == 1 && ...
        exist('Green_Infrastructure_History', 'var') && exist('Paths', 'var') && isfield(Paths, 'Tables')
    try
        writetable(Green_Infrastructure_History, fullfile(Paths.Tables, 'Green_Infrastructure_Facilities.csv'));
    catch gi_write_error
        warning('Green-infrastructure facility series not written: %s', gi_write_error.message);
    end
end
tempDir = fullfile(Paths.Temp);
map_checkpoint = fullfile(tempDir, ['save_map_hydro_' num2str(store) '.mat']);
map_checkpoint_tmp = [map_checkpoint '.tmp.mat'];
save(map_checkpoint_tmp, 'Maps', '-v7.3');
movefile(map_checkpoint_tmp, map_checkpoint, 'f');


%% Urban drainage records and summaries
if flags.flag_urban_drainage == 1
    if isfield(Paths, 'Tables')
        drainage_output_folder = Paths.Tables;
    else
        drainage_output_folder = Paths.Results;
    end
    hp2d_urban_drainage_write_outputs(Drainage_States, drainage_output_folder);
    fprintf(['Urban drainage: outfall outflow %.3f m3, outfall inflow %.3f m3, ' ...
        'storage %.3f m3, %d substeps in %d surface steps (at most %d).\n'], ...
        Drainage_States.State.cumulative_outfall_outflow_m3, ...
        Drainage_States.State.cumulative_outfall_inflow_m3, ...
        sum(Drainage_States.State.node_volume_m3), Drainage_States.State.total_substeps, ...
        Drainage_States.State.surface_steps, Drainage_States.State.max_substeps);
end

%% Returning Variables to CPU
if flags.flag_GPU == 1

    % ---- Gather structs (deep) ----
    BC_States            = gather_deep(BC_States);
    CA_States            = gather_deep(CA_States);
    Courant_Parameters   = gather_deep(Courant_Parameters);
    depths               = gather_deep(depths);
    Elevation_Properties = gather_deep(Elevation_Properties);
    GIS_data             = gather_deep(GIS_data);
    Hydro_States         = gather_deep(Hydro_States);
    Inflow_Parameters    = gather_deep(Inflow_Parameters);
    LULC_Properties      = gather_deep(LULC_Properties);
    Rainfall_Parameters  = gather_deep(Rainfall_Parameters);
    recording_parameters = gather_deep(recording_parameters);
    running_control      = gather_deep(running_control);
    Soil_Properties      = gather_deep(Soil_Properties);
    Wshed_Properties     = gather_deep(Wshed_Properties);
    outlet_states        = gather_deep(outlet_states);
    velocities           = gather_deep(velocities);
    gauges               = gather_deep(gauges);

    if exist('hux_prev','var'); hux_prev = gather_deep(hux_prev); end
    if exist('huy_prev','var'); huy_prev = gather_deep(huy_prev); end
    if exist('eta_t','var');    eta_t    = gather_deep(eta_t);    end
    if exist('V_t','var');      V_t      = gather_deep(V_t);      end
    if exist('Hf','var');       Hf       = gather_deep(Hf);       end
    if exist('outflow_bates','var'); outflow_bates = gather_deep(outflow_bates); end
    if exist('outflow_prev','var');  outflow_prev  = gather_deep(outflow_prev);  end

    % IMPORTANT: gather flags LAST (or keep it as CPU-only always)
    flags                = gather_deep(flags);

    %     if flags.flag_obs_gauges == 1
    %         gauges = gather_deep(gauges);
    %         gauges.labels_observed_string = extra_parameters.gauges.labels_observed_string; % keep label text
    %     end

    if flags.flag_human_instability > 0
        Human_Instability = gather_deep(Human_Instability);
    end

    if flags.flag_waterquality == 1
        WQ_States = gather_deep(WQ_States);
    end

    if flags.flag_spatial_rainfall == 1
        Spatial_Rainfall_Parameters = gather_deep(Spatial_Rainfall_Parameters);
    end

    if flags.flag_ETP == 1
        ETP_Parameters = gather_deep(ETP_Parameters);
    end

    % ---- Gather "plain" arrays (also safe via gather_deep) ----
    elevation                = gather_deep(elevation);
    idx_nan                  = gather_deep(idx_nan);
    idx_outlet               = gather_deep(idx_outlet);
    k                        = gather_deep(k);
    nx                       = gather_deep(nx);
    outlet_index             = gather_deep(outlet_index);
    outlet_runoff_volume     = gather_deep(outlet_runoff_volume);
    outlet_type              = gather_deep(outlet_type);
    slope_outlet             = gather_deep(slope_outlet);
    t                        = gather_deep(t);
    t_previous               = gather_deep(t_previous);
    time_calculation_routing  = gather_deep(time_calculation_routing);
    time_step                = gather_deep(time_step);
    time_step_model          = gather_deep(time_step_model);
    tmin_wq                  = gather_deep(tmin_wq);
    C                        = gather_deep(C);
    min_soil_moisture        = gather_deep(min_soil_moisture);
    cumulative_infiltration  = gather_deep(cumulative_infiltration);
    max_GW_depth             = gather(max_GW_depth);
    if exist('Subsurface', 'var') && isstruct(Subsurface)
        Subsurface.water_mm = gather(Subsurface.water_mm);
        column_fields = fieldnames(Subsurface.column);
        for column_index = 1:numel(column_fields)
            Subsurface.column.(column_fields{column_index}) = ...
                gather(Subsurface.column.(column_fields{column_index}));
        end
    end
    cumulative_recharge      = gather(cumulative_recharge);

    if flags.flag_waterquality == 1
        idx_nan_5 = gather_deep(idx_nan_5);
        Out_Conc  = gather_deep(Out_Conc);
    end
end


%% Save Workspace for post-processing
try
    workspace_checkpoint = fullfile(pwd, 'modeled_results.mat');
    workspace_checkpoint_tmp = [workspace_checkpoint '.tmp.mat'];
    save(workspace_checkpoint_tmp, '-v7.3')
    movefile(workspace_checkpoint_tmp, workspace_checkpoint, 'f');
end

function x = gather_deep(x)
%GATHER_DEEP  Recursively gather gpuArray content inside structs/cells/arrays.
% Safe for strings/chars/logicals/datetimes/function handles/etc.

% 1) If it's a gpuArray, gather it immediately
if isa(x, 'gpuArray')
    x = gather(x);
    return
end

% 2) Struct: recurse through all fields (handles nested structs too)
if isstruct(x)
    fn = fieldnames(x);
    for ii = 1:numel(x)           % handle struct arrays
        for k = 1:numel(fn)
            f = fn{k};
            x(ii).(f) = gather_deep(x(ii).(f));
        end
    end
    return
end

% 3) Cell: recurse each cell element
if iscell(x)
    for i = 1:numel(x)
        x{i} = gather_deep(x{i});
    end
    return
end

% 4) Tables/timetables: recurse variable-wise (optional but safe)
if istable(x)
    vnames = x.Properties.VariableNames;
    for k = 1:numel(vnames)
        x.(vnames{k}) = gather_deep(x.(vnames{k}));
    end
    return
end

% 5) Everything else: leave as-is (char/string/logical/datetime/function_handle/etc.)
end

function leftovers = find_gpu_leftovers_in_workspace()
w = evalin('caller','whos');
leftovers = {};
for i = 1:numel(w)
    name = w(i).name;
    val  = evalin('caller', name);
    if contains_gpu(val)
        leftovers{end+1} = name; %#ok<AGROW>
    end
end
end

function tf = contains_gpu(x)
if isa(x,'gpuArray')
    tf = true; return
elseif isstruct(x)
    tf = false;
    fn = fieldnames(x);
    for ii = 1:numel(x)
        for k = 1:numel(fn)
            if contains_gpu(x(ii).(fn{k})), tf = true; return; end
        end
    end
elseif iscell(x)
    tf = false;
    for i = 1:numel(x)
        if contains_gpu(x{i}), tf = true; return; end
    end
elseif istable(x)
    tf = false;
    vn = x.Properties.VariableNames;
    for k = 1:numel(vn)
        if contains_gpu(x.(vn{k})), tf = true; return; end
    end
else
    tf = false;
end
end
