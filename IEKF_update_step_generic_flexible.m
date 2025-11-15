function [IEKF, vSensor] = IEKF_update_step_generic_flexible(IEKF, vSensor, Xsens, ...
    IMU_frames, osimModel, state, t, torqueGens, ground, GravityVec, str2, ...
    coords, vSensor4, ii, nCoords, sensor_IMU_indices)
    
    import org.opensim.modeling.*;
    
    % Get previous states
    x_prev = IEKF.x_upds(:,end);
    x_iter = IEKF.x_updsIter(:,end);
    P_prev = IEKF.P_upds(:,:,end);
    
    % Set state to updated iteration values
    for i = 1:nCoords
        coords{i}.setValue(state, x_iter(i));
        coords{i}.setSpeedValue(state, x_iter(nCoords + i));
        torqueGens{i}.setValue(x_iter(2*nCoords + i));
    end
    
    % Realize acceleration
    osimModel.realizeAcceleration(state);
    
    % Number of sensor IMUs
    nSensorIMUs = length(sensor_IMU_indices);
    
    % Compute virtual sensor measurements for each sensor IMU
    local_AngVel = cell(nSensorIMUs, 1);
    local_LinAcc = cell(nSensorIMUs, 1);
    local_Gravity = cell(nSensorIMUs, 1);
    
    for imu_idx = 1:nSensorIMUs
        actual_imu = sensor_IMU_indices(imu_idx);
        IMU = IMU_frames{imu_idx};
        
        % Angular velocity
        ground_angvel = IMU.getAngularVelocityInGround(state);
        local_angvel = ground.expressVectorInAnotherFrame(state, ground_angvel, IMU);
        local_AngVel{imu_idx} = [local_angvel.get(0); local_angvel.get(1); local_angvel.get(2)];
        vSensor.(sprintf('IMU%d_AngVel', actual_imu))(:, t+1) = local_AngVel{imu_idx};
        
        % Gravity
        local_grav = ground.expressVectorInAnotherFrame(state, GravityVec, IMU);
        local_Gravity{imu_idx} = [local_grav.get(0); local_grav.get(1); local_grav.get(2)];
        vSensor.(sprintf('IMU%d_Gravity', actual_imu))(:, t+1) = local_Gravity{imu_idx};
        
        % Linear acceleration
        ground_linacc = IMU.getLinearAccelerationInGround(state);
        local_linacc = ground.expressVectorInAnotherFrame(state, ground_linacc, IMU);
        local_LinAcc{imu_idx} = [local_linacc.get(0); local_linacc.get(1); local_linacc.get(2)];
        vSensor.(sprintf('IMU%d_LinAcc', actual_imu))(:, t+1) = local_LinAcc{imu_idx};
    end
    
    % Build predicted measurement vector
    h_pred = [];
    for imu_idx = 1:nSensorIMUs
        h_pred = [h_pred; 
                  local_AngVel{imu_idx};
                  local_LinAcc{imu_idx} + local_Gravity{imu_idx}];
    end
    
    % Set operation point
    OP = x_iter;
    EvaluateOP = h_pred;
    
    [numRows1, ~] = size(EvaluateOP);
    [numRows2, ~] = size(OP);
    
    % Perturbation step
    h_step = 1.e-8;
    J = NaN(numRows1, numRows2);
    stateToBePerturbed = State(state);
    
    % Compute measurement Jacobian H
    for i = 1:numRows2
        OPperturb = OP;
        OPperturb(i) = OPperturb(i) + h_step;
        
        % Set perturbed state
        for j = 1:nCoords
            coords{j}.setValue(stateToBePerturbed, OPperturb(j));
            coords{j}.setSpeedValue(stateToBePerturbed, OPperturb(nCoords + j));
            torqueGens{j}.setValue(OPperturb(2*nCoords + j));
        end
        
        % Realize
        osimModel.realizeAcceleration(stateToBePerturbed);
        
        % Compute perturbed measurements
        h_perturbed = [];
        for imu_idx = 1:nSensorIMUs
            IMU = IMU_frames{imu_idx};
            
            % Angular velocity perturbed
            ground_angvel_p = IMU.getAngularVelocityInGround(stateToBePerturbed);
            local_angvel_p = ground.expressVectorInAnotherFrame(stateToBePerturbed, ground_angvel_p, IMU);
            angvel_p = [local_angvel_p.get(0); local_angvel_p.get(1); local_angvel_p.get(2)];
            
            % Gravity perturbed
            local_grav_p = ground.expressVectorInAnotherFrame(stateToBePerturbed, GravityVec, IMU);
            grav_p = [local_grav_p.get(0); local_grav_p.get(1); local_grav_p.get(2)];
            
            % Linear acceleration perturbed
            ground_linacc_p = IMU.getLinearAccelerationInGround(stateToBePerturbed);
            local_linacc_p = ground.expressVectorInAnotherFrame(stateToBePerturbed, ground_linacc_p, IMU);
            linacc_p = [local_linacc_p.get(0); local_linacc_p.get(1); local_linacc_p.get(2)];
            
            h_perturbed = [h_perturbed; angvel_p; linacc_p + grav_p];
        end
        
        % Compute Jacobian column
        J(:, i) = (round(h_perturbed, 15) - round(h_pred, 15)) / h_step;
    end
    
    J = round(J, 7);
    IEKF.H_current(:,:,end+1) = J;
    
    % Measurement noise Jacobian (identity)
    IEKF.M_current(:,:,end+1) = eye(numRows1);
    
    % Innovation covariance
    IEKF.S_current(:,:,end+1) = (IEKF.H_current(:,:,end) * P_prev * IEKF.H_current(:,:,end)') + ...
                                (IEKF.M_current(:,:,end) * IEKF.R * IEKF.M_current(:,:,end)');
    
    % Kalman Gain: K = P*H'*S^-1
    IEKF.K_current(:,:,end+1) = P_prev * (IEKF.H_current(:,:,end)') / IEKF.S_current(:,:,end);
    
    % Store predicted measurement
    IEKF.h_current(:,:,end+1) = h_pred;
    
    % Predicted linearized measurement: hat{y} = h(x_iter,0) + H*(x_prev - x_iter)
    IEKF.hat_y_localF(:,:,end+1) = IEKF.h_current(:,:,end) + ...
                                    (IEKF.H_current(:,:,end) * (x_prev - x_iter));
    
    % Get actual measurements from Xsens
    y_localX = [];
    for imu_idx = 1:nSensorIMUs
        actual_imu = sensor_IMU_indices(imu_idx);
        
        yNoise_AngVel = [Xsens.(sprintf('IMU%d_AngVel', actual_imu))(1, t+1);
                         Xsens.(sprintf('IMU%d_AngVel', actual_imu))(2, t+1);
                         Xsens.(sprintf('IMU%d_AngVel', actual_imu))(3, t+1)];
        
        yNoise_LinAcc = [Xsens.(sprintf('IMU%d_LinAcc', actual_imu))(1, t+1);
                         Xsens.(sprintf('IMU%d_LinAcc', actual_imu))(2, t+1);
                         Xsens.(sprintf('IMU%d_LinAcc', actual_imu))(3, t+1)];
        
        y_localX = [y_localX; yNoise_AngVel; yNoise_LinAcc];
    end
    
    % Compute innovation (measurement residual)
    IEKF.e_current(:,:,end+1) = y_localX - IEKF.hat_y_localF(:,end);
    
    % Update state estimate: x_update = x_prev + K*e
    x_update = x_prev + (IEKF.K_current(:,:,end) * IEKF.e_current(:,:,end));
    
    if str2 == 'y'
        disp('x_prev')
        disp(x_prev)
        disp('x_iter')
        disp(x_iter)
        disp('x_update')
        disp(x_update)
    end
    
    IEKF.x_updsIter(:,end+1) = x_update;
end