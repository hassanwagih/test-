%% ShoulderElevation N-DOF with Flexible IMU Configuration
% OPTIMIZED VERSION with Automatic Coordinate Indexing + GRAVITY COMPENSATION + INVERSE DYNAMICS INIT
clear all;
close all;
clc;

addpath("5DOF\")

import org.opensim.modeling.*;
path='C:\OpenSim 4.4\Geometry';
ModelVisualizer.addDirToGeometrySearchPaths(path);

%% ======================== CONFIGURATION ========================
% Define coordinate indices to use (can be any subset)
coordIndex = [0, 1, 2, 6, 7, 8, 9, 10, 11, 12, 13, 14]; % shoulder_elv, plane_of_elev, elbow_flexion, pro_sup, etc.
nCoords = length(coordIndex);

% Model and data paths
basemodelFilename = 'Model/subject1_flxbonepin_4IMUs89.osim';
load('IMU_Results/vSensor_abdbonepin_5DoF.mat')
load datasettest.mat;

% ======================== IMU CONFIGURATION ========================
% Define ALL IMUs in the model (for loading data)
all_IMU_bodies = {'thorax', 'scapula', 'humerus', 'radius'};
all_IMU_names = {'thorax_imu', 'scapula_imu', 'humerus_imu', 'radius_imu'};
nTotalIMUs = length(all_IMU_bodies);

% Define which IMUs to use for measurements (indices into all_IMU_bodies)
sensor_IMU_indices = [1, 2, 3, 4]; % all IMUs

nSensorIMUs = length(sensor_IMU_indices);

% Extract sensor IMU information
sensor_IMU_bodies = all_IMU_bodies(sensor_IMU_indices);
sensor_IMU_names = all_IMU_names(sensor_IMU_indices);

fprintf('Using %d sensor IMUs:\n', nSensorIMUs);
for i = 1:nSensorIMUs
    fprintf('  IMU%d: %s (%s)\n', sensor_IMU_indices(i), sensor_IMU_bodies{i}, sensor_IMU_names{i});
end

%% ======================== MODEL SETUP ========================
Model_template = Model(basemodelFilename);
osimModel = Model_template.clone();
osimModel.setUseVisualizer(true);
modelFilename = 'Model/subject1_flxbonepin_4IMUs54820.osim';
osimModel.print(modelFilename);

%% ======================== ADD GRAVITY COMPENSATION ========================
fprintf('\n');
prompt_gravity = 'Add gravity compensation force? (0=no, 1=yes): ';
use_gravity_comp = input(prompt_gravity);

if use_gravity_comp == 1
    % Add fixed upward force at thorax to counteract gravity
    osimModel = addGravityCompensationForce(osimModel);
    
    % Re-save model with the compensation force included
    osimModel.print(modelFilename);
    fprintf('Model saved with gravity compensation force.\n\n');
else
    fprintf('No gravity compensation added.\n');
    fprintf('WARNING: Model may collapse under gravity without support!\n\n');
end

%% ======================== LOAD IMU DATA ========================
SampleFreq = 100; % Hz
Xsens = struct;

% Load ALL IMU data (we might use any combination)
for i = 1:nTotalIMUs
    Xsens.(sprintf('IMU%d_LinAcc', i)) = IMULinAcc{i, 1}';
    Xsens.(sprintf('IMU%d_AngVel', i)) = IMUAngularVel{1, i}';
end

Xsens.TotalSimulationTimeValue = size(Xsens.IMU1_LinAcc, 2);

load cov.mat
clear vSensor

%% ======================== TIME SELECTION ========================
% Plot sensor IMUs only
figure;
nTotalPlots = nSensorIMUs * 2;
nRows = ceil(nTotalPlots / 2);
tcl = tiledlayout(nRows, 2);

for i = 1:nSensorIMUs
    imu_idx = sensor_IMU_indices(i);
    
    % Linear Acceleration plot
    nexttile(tcl)
    plot([0:1/SampleFreq:(Xsens.TotalSimulationTimeValue-1)/SampleFreq], ...
         Xsens.(sprintf('IMU%d_LinAcc', imu_idx))')
    ylim([-10 10])
    title(sprintf('IMU%d (%s) Linear Acceleration', imu_idx, sensor_IMU_bodies{i}))
    xlabel('time [s]')
    ylabel('acceleration [m/s^2]')
    grid on
    
    % Angular Velocity plot
    nexttile(tcl)
    plot([0:1/SampleFreq:(Xsens.TotalSimulationTimeValue-1)/SampleFreq], ...
         Xsens.(sprintf('IMU%d_AngVel', imu_idx))')
    ylim([-10 10])
    title(sprintf('IMU%d (%s) Angular Velocity', imu_idx, sensor_IMU_bodies{i}))
    xlabel('time [s]')
    ylabel('angular velocity [rad/s]')
    grid on
end

StartTime = 0.5;
startEntryXsensIMUData = StartTime * SampleFreq;

fprintf('\n');
prompt4 = 'Specify the end time in seconds  = ';
FinalTime = input(prompt4);
finalEntryXsensIMUData = FinalTime * SampleFreq;

% Trim IMU data for ALL sensors
for i = 1:nTotalIMUs
    Xsens.(sprintf('IMU%d_AngVel', i)) = [zeros(3,1), ...
        Xsens.(sprintf('IMU%d_AngVel', i))(:, startEntryXsensIMUData:finalEntryXsensIMUData)];
    Xsens.(sprintf('IMU%d_LinAcc', i)) = [zeros(3,1), ...
        Xsens.(sprintf('IMU%d_LinAcc', i))(:, startEntryXsensIMUData:finalEntryXsensIMUData)];
end

% Create time vector
first_sensor_imu = sensor_IMU_indices(1);
Xsens.T = [];
Xsens.T(1,end+1) = 0;
dTime = 1/SampleFreq;
for t = 1:(size(Xsens.(sprintf('IMU%d_AngVel', first_sensor_imu))(1, :), 2)-2)
    Xsens.T(end+1) = t*dTime;
end
Xsens.TotalSimulationTimeValue = length(Xsens.T);

%% ======================== CREATE ACTUATORS ========================
coordSet = osimModel.getCoordinateSet();
optimalForce = 1;

% Store coordinate and actuator objects
coords = cell(nCoords, 1);
actuators = cell(nCoords, 1);
torqueGens = cell(nCoords, 1);

for i = 1:nCoords
    coords{i} = coordSet.get(coordIndex(i));
    actuators{i} = CoordinateActuator(char(coords{i}.getName()));
    actuators{i}.setOptimalForce(optimalForce);
    actuators{i}.setName(coords{i}.getName());
    actuators{i}.setMaxControl(Inf);
    actuators{i}.setMinControl(-Inf);
    osimModel.addForce(actuators{i});
end

%% ======================== INITIAL CONDITIONS ========================
ground = osimModel.getGround();
Gravity = -9.81;
osimModel.setGravity(Vec3(0, Gravity, 0));
GravityVec = Vec3(0, -Gravity, 0);
PerturbValue = deg2rad(0);

% Initialize the model first to get working state
tempInitState = osimModel.initSystem();

% Prompt user for initial condition source
fprintf('\n');
prompt_init = 'Load initial conditions from motion file? (0=use model default values, 1=load from flxbonepin_ik_new.mot): ';
use_motion_file = input(prompt_init);

% Store which coordinates were originally locked
was_locked = false(nCoords, 1);
for i = 1:nCoords
    was_locked(i) = coords{i}.getLocked(tempInitState);
end

if use_motion_file == 1
    % Load motion file
    motionFilePath = 'flxbonepin_ik_new.mot';
    
    if ~exist(motionFilePath, 'file')
        warning('Motion file not found: %s. Using model default values instead.', motionFilePath);
        use_motion_file = 0;
    else
        fprintf('Loading initial conditions from %s...\n', motionFilePath);
        
        % Read the motion file
        motionData = Storage(motionFilePath);
        
        % Get ALL coordinate names in the model
        nAllCoords = coordSet.getSize();
        
        % Get the first time point
        stateVector = motionData.getStateVector(0);
        stateVectorVec3 = stateVector.getData();
        
        % FIRST: Unlock ALL coordinates temporarily
        fprintf('\nUnlocking all coordinates temporarily...\n');
        for i = 0:(nAllCoords-1)
            currentCoord = coordSet.get(i);
            currentCoord.setDefaultLocked(false);
        end
        
        % Initialize system with unlocked coordinates
        tempState = osimModel.initSystem();
        
        % Set values for ALL coordinates from motion file
        fprintf('\nSetting ALL coordinates from motion file:\n');
        for i = 0:(nAllCoords-1)
            currentCoord = coordSet.get(i);
            coordName = char(currentCoord.getName());
            colIndex = motionData.getStateIndex(coordName);
            
            if colIndex >= 0
                value_from_file = stateVectorVec3.get(colIndex);
                
                % Check if this is a translation coordinate (contains 'tx', 'ty', or 'tz')
                is_translation = contains(lower(coordName), {'_tx', '_ty', '_tz'});
                
                if is_translation
                    % It's already in meters, don't convert
                    value_to_set = value_from_file;
                    fprintf('  %s: %.6f m [translation]\n', coordName, value_to_set);
                else
                    % It's a rotation, convert from degrees to radians
                    value_to_set = deg2rad(value_from_file);
                    fprintf('  %s: %.6f rad (%.2f deg)\n', coordName, value_to_set, value_from_file);
                end
                
                currentCoord.setDefaultValue(value_to_set);
            else
                fprintf('  %s: not found in motion file, keeping model default\n', coordName);
            end
        end
        
        % NOW: Lock back the coordinates that were originally locked
        fprintf('\nLocking back originally locked coordinates:\n');
        for i = 1:nCoords
            if was_locked(i)
                coords{i}.setDefaultLocked(true);
                fprintf('  %s: locked\n', char(coords{i}.getName()));
            end
        end
        
        % Also need to check and lock any OTHER coordinates in the model that should be locked
        % by checking the original model file
        fprintf('\nRestoring locked state for all other coordinates...\n');
        for i = 0:(nAllCoords-1)
            currentCoord = coordSet.get(i);
            currentCoordName = char(currentCoord.getName());
            
            % Check if this coordinate was in our estimation set
            inOurSet = false;
            for j = 1:nCoords
                if coordIndex(j) == i
                    inOurSet = true;
                    break;
                end
            end
            
            % If not in our set, check the original model to see if it should be locked
            if ~inOurSet
                % Read original model to get locked state
                origModel = Model(basemodelFilename);
                origCoordSet = origModel.getCoordinateSet();
                origCoord = origCoordSet.get(i);
                origLocked = origCoord.getDefaultLocked();
                
                currentCoord.setDefaultLocked(origLocked);
                
                if origLocked
                    fprintf('  %s: locked (from original model)\n', currentCoordName);
                end
            end
        end
        
        % IMPORTANT: Finalize connections before saving
        osimModel.finalizeConnections();
        
        % Re-initialize system with correct locked/unlocked states
        osimModel.initSystem();
        
        % Save the model with updated initial conditions and correct locking
        osimModel.print(modelFilename);
        fprintf('\nModel saved with updated initial conditions and restored locking.\n');
        
        fprintf('\nAll coordinates set from motion file and locking restored.\n\n');
    end
end

if use_motion_file == 0
    % Automatically extract initial joint angles from the model
    fprintf('\nUsing model default initial joint angles:\n');
    for i = 1:nCoords
        coordName = char(coords{i}.getName());
        value = coords{i}.getDefaultValue();
        
        % Check if translation
        is_translation = contains(lower(coordName), {'_tx', '_ty', '_tz'});
        
        if is_translation
            fprintf('  %s: %.6f m\n', coordName, value);
        else
            fprintf('  %s: %.6f rad (%.3f deg)\n', coordName, value, rad2deg(value));
        end
    end
    fprintf('\n');
end

%% ======================== COMPUTE COORDINATE MAPPING (BEFORE ID) ========================
fprintf('\n=== Computing Automatic Coordinate Mapping ===\n');
coordMapping = computeCoordinateMapping(osimModel, coordIndex);

%% ======================== INVERSE DYNAMICS INITIALIZATION ========================
fprintf('\n');
prompt_id = 'Perform inverse dynamics to initialize joint torques? (0=no, 1=yes): ';
use_inverse_dynamics = input(prompt_id);

tau_init_vec = zeros(nCoords, 1);

if use_inverse_dynamics == 1
    fprintf('\nPerforming inverse dynamics at initial state (static equilibrium)...\n');
    fprintf('Computing torques needed to maintain initial position against gravity...\n\n');
    
    % Create inverse dynamics solver
    idSolver = InverseDynamicsSolver(osimModel);
    
    % Use the already initialized state from coordinate mapping
    % Don't call initSystem() again - it causes issues
    state_id = osimModel.getWorkingState();
    
    % Set ALL velocities to ZERO for static equilibrium
    fprintf('Setting all velocities to zero (static equilibrium condition)...\n');
    nAllCoords = coordSet.getSize();
    for i = 0:(nAllCoords-1)
        currentCoord = coordSet.get(i);
        currentCoord.setSpeedValue(state_id, 0.0);
    end
    
    % Realize to velocity stage
    osimModel.realizeVelocity(state_id);
    
    % Set ALL accelerations to ZERO for static equilibrium
    fprintf('Using zero accelerations (static equilibrium condition)...\n');
    osimModel.realizeAcceleration(state_id);
    
    % Create zero acceleration vector
    udot_zero = Vector(state_id.getNU(), 0.0);
    
    % Solve inverse dynamics with zero velocities and zero accelerations
    generalizedForces = idSolver.solve(state_id, udot_zero);
    
    fprintf('\n=== DEBUG: Checking coordinate-to-mobility mapping ===\n');
    fprintf('Total generalized forces from ID: %d\n', generalizedForces.size());
    fprintf('Number of U (mobilities): %d\n', state_id.getNU());
    fprintf('Our coordinates: %d\n\n', nCoords);
    
    % Extract torques for our coordinates using the coordMapping
    fprintf('Inverse dynamics results (static equilibrium torques):\n');
    fprintf('%-25s | %-10s | %-12s | %-12s\n', 'Coordinate', 'Coord Idx', 'U Index', 'Torque/Force');
    fprintf('%s\n', repmat('-', 1, 70));
    
    for i = 1:nCoords
        coordName = char(coords{i}.getName());
        
        % Use the coordMapping to get the correct U index
        uIdx = coordMapping.uIdx(i);
        
        % Get the generalized force at this U index
        tau_id = generalizedForces.get(uIdx);
        tau_init_vec(i) = tau_id;
        
        % Check if it's a translation coordinate
        is_translation = contains(lower(coordName), {'_tx', '_ty', '_tz'});
        
        if is_translation
            fprintf('%-25s | %-10d | %-12d | %+.6f N\n', coordName, coordIndex(i), uIdx, tau_id);
        else
            fprintf('%-25s | %-10d | %-12d | %+.6f Nm\n', coordName, coordIndex(i), uIdx, tau_id);
        end
    end
    fprintf('%s\n\n', repmat('-', 1, 70));
    
    fprintf('Note: These torques account for:\n');
    fprintf('  - Gravitational forces on all body segments\n');
    fprintf('  - Joint coupling effects\n');
    fprintf('  - Moment arms at the initial configuration\n');
    
    if use_gravity_comp == 1
        fprintf('\nWARNING: Gravity compensation is enabled!\n');
        fprintf('The computed torques may be close to zero because gravity is already compensated.\n');
        fprintf('Consider disabling gravity compensation if you want realistic joint torques.\n');
    end
    
    fprintf('\nUsing inverse dynamics torques as initial torques for IEKF.\n');
    fprintf('Note: These torques will be set when creating the controllers below.\n\n');
else
    fprintf('Using zero initial torques.\n\n');
end

%% ======================== SET INITIAL CONDITIONS ========================
% Create controllers and set initial conditions
q_init_vec = zeros(nCoords, 1);
u_init_vec = zeros(nCoords, 1);

for i = 1:nCoords
    brain = PrescribedController();
    brain.setName(sprintf('Brain%d', i+1));
    brain.addActuator(actuators{i});
    
    angle_rad = coords{i}.getDefaultValue() + PerturbValue;
    angle_rad_s = coords{i}.getDefaultSpeedValue();
    tau = tau_init_vec(i); % Use ID result or zero
    
    coords{i}.setDefaultValue(angle_rad);
    coords{i}.setDefaultSpeedValue(angle_rad_s);
    
    torqueGens{i} = Constant(tau);
    brain.prescribeControlForActuator(string(actuators{i}), torqueGens{i});
    osimModel.addController(brain);
    
    q_init_vec(i) = angle_rad;
    u_init_vec(i) = angle_rad_s;
end

%% ======================== COMPUTE COORDINATE MAPPING (BEFORE ID) ========================
fprintf('\n=== Computing Automatic Coordinate Mapping ===\n');
coordMapping = computeCoordinateMapping(osimModel, coordIndex);

%% ======================== LOAD IMU FRAMES ========================
% Load ALL IMU frames
all_IMU_frames = cell(nTotalIMUs, 1);
for i = 1:nTotalIMUs
    all_IMU_frames{i} = PhysicalOffsetFrame.safeDownCast(...
        osimModel.getComponent(sprintf('bodyset/%s/%s', all_IMU_bodies{i}, all_IMU_names{i})));
end

% Extract sensor IMU frames
sensor_IMU_frames = all_IMU_frames(sensor_IMU_indices);

%% ======================== INITIALIZE SYSTEM ========================
state = osimModel.initSystem();
sviz = osimModel.updVisualizer().updSimbodyVisualizer();
sviz.setShowSimTime(true);
osimModel.print(modelFilename);

%% ======================== INITIALIZE IEKF ========================
[IEKF, vSensor] = IEKF_init_generic_flexible(q_init_vec, u_init_vec, tau_init_vec, ...
                                              Covariances, nCoords, sensor_IMU_indices);
reportTimeInterval = 1/SampleFreq;

%% ======================== MAIN SIMULATION LOOP ========================
tic

IEKF.dTime = reportTimeInterval;
IEKF.finalTime = Xsens.T(end);
IEKF.n = round(IEKF.finalTime/IEKF.dTime);
IEKF.NoI = 3;
h = waitbar(0, 'Please wait...');

manager = Manager(osimModel);
manager.setIntegratorAccuracy(1e-1);
manager.initialize(state);

str2 = 'n'; % Debug flag

for t = 1:IEKF.n
    % Predict step part 1
    IEKF = IEKF_predict_step_part_1_generic(IEKF, osimModel, state, torqueGens, ...
        t, str2, coords, coordMapping, nCoords);

    % Reset torques
    for i = 1:nCoords
        torqueGens{i}.setValue(IEKF.tau_prev(i,1));
    end
    
    osimModel.realizeAcceleration(state);
    state.setTime((t-1)*IEKF.dTime);
    state = manager.integrate(t*IEKF.dTime);
    
    % Predict step part 2
    IEKF = IEKF_predict_step_part_2_generic(IEKF, osimModel, state, t, str2, ...
        coordMapping, nCoords);
    
    vSensor4 = [];
    
    % Update step (iterate)
    for ii = 1:3
        [IEKF, vSensor] = IEKF_update_step_generic_flexible(IEKF, vSensor, Xsens, ...
            sensor_IMU_frames, osimModel, state, t, torqueGens, ...
            ground, GravityVec, str2, coords, vSensor4, ii, nCoords, sensor_IMU_indices);
    end
    
    % Finalize update
    IEKF.x_upds(:,end) = IEKF.x_updsIter(:,end);
    P_prev = IEKF.P_upds(:,:,end);
    P_update = (eye(IEKF.Dx) - (IEKF.K_current(:,:,end) * IEKF.H_current(:,:,end))) * P_prev;
    IEKF.P_upds(:,:,end) = P_update;
    
    % Set updated states
    for i = 1:nCoords
        coords{i}.setValue(state, IEKF.x_upds(i,end));
        coords{i}.setSpeedValue(state, IEKF.x_upds(nCoords+i,end));
        torqueGens{i}.setValue(IEKF.x_upds(2*nCoords+i,end));
    end
    
    osimModel.realizeAcceleration(state);
    KinEnrgy(:,t) = osimModel.calcKineticEnergy(state);
    potential_energy(:,t) = osimModel.calcPotentialEnergy(state);
    
    waitbar(t/IEKF.n, h)
end

toc
close all


%% ======================== RESULTS ========================
IEKFIMUMARKERS2 = IEKF;

figure(11);
plot(IEKFIMUMARKERS2.T(1,:)+StartTime, rad2deg(IEKFIMUMARKERS2.x_upds(1:nCoords,:)));
xlabel('time [s]')
ylabel('angle [deg]')
legend(cellfun(@(c) char(c.getName()), coords, 'UniformOutput', false))
title(sprintf('Joint Angles (using %d IMUs)', nSensorIMUs))
grid on

figure(12);
plot(IEKFIMUMARKERS2.T(1,:)+StartTime, rad2deg(IEKFIMUMARKERS2.x_upds(nCoords+1:2*nCoords,:)));
xlabel('time [s]')
ylabel('angular velocity [deg/s]')
legend(cellfun(@(c) char(c.getName()), coords, 'UniformOutput', false))
title(sprintf('Joint Velocities (using %d IMUs)', nSensorIMUs))
grid on

figure(13);
plot(IEKFIMUMARKERS2.T(1,:)+StartTime, IEKFIMUMARKERS2.x_upds(2*nCoords+1:3*nCoords,:));
xlabel('time [s]')
ylabel('torque [Nm]')
legend(cellfun(@(c) char(c.getName()), coords, 'UniformOutput', false))
title(sprintf('Joint Torques (using %d IMUs)', nSensorIMUs))
grid on

ROM_q1 = max(rad2deg(IEKFIMUMARKERS2.x_upds(1,:))) - min(rad2deg(IEKFIMUMARKERS2.x_upds(1,:)))
ROM_q2 = max(rad2deg(IEKFIMUMARKERS2.x_upds(2,:))) - min(rad2deg(IEKFIMUMARKERS2.x_upds(2,:)))

%% ======================== SAVE RESULTS ========================
prompt5 = 'Do you want to save this motion? (0=no, 1=yes) ';
save_mot = input(prompt5);

if save_mot
    disp('Saving...')
    coordinateNames = cellfun(@(a) string(a), actuators, 'UniformOutput', false);
    coordinateNames = [coordinateNames{:}];
    generalizedCoordinates = IEKF.x_upds(1:nCoords,:)';
    time = IEKF.T;
    savename = input('Enter title of file (put between apostrophe): ');
    
    exportToMOT(time, generalizedCoordinates, coordinateNames, ['IEKF_Results/', savename,'.mot'])
    
    time = IEKF.T + StartTime;
    
    % Save configuration info
    config_info = struct;
    config_info.sensor_IMU_indices = sensor_IMU_indices;
    config_info.sensor_IMU_bodies = sensor_IMU_bodies;
    config_info.sensor_IMU_names = sensor_IMU_names;
    config_info.nSensorIMUs = nSensorIMUs;
    config_info.coordIndex = coordIndex;
    config_info.coordMapping = coordMapping;
    config_info.use_motion_file = use_motion_file;
    config_info.motion_file_path = 'flxbonepin_ik.mot';
    config_info.gravity_compensation = use_gravity_comp;
    config_info.use_inverse_dynamics = use_inverse_dynamics;
    config_info.tau_init_vec = tau_init_vec;
    
    save(['IEKF_Results/',savename], 'StartTime', 'FinalTime', 'generalizedCoordinates', ...
        'coordinateNames', 'time', 'vSensor', 'Xsens', 'IEKF', 'config_info')
    
    fprintf('Results saved with %d sensor IMUs: ', nSensorIMUs);
    fprintf('%d ', sensor_IMU_indices);
    fprintf('\n');
    if use_motion_file == 1
        fprintf('Initial conditions were loaded from motion file.\n');
    else
        fprintf('Initial conditions were loaded from model defaults.\n');
    end
    if use_gravity_comp == 1
        fprintf('Gravity compensation force was enabled.\n');
    end
    if use_inverse_dynamics == 1
        fprintf('Initial torques were computed using inverse dynamics.\n');
    end
end