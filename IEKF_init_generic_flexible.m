function [IEKF, vSensor] = IEKF_init_generic_flexible(q_init, u_init, tau_init, Covariances, nCoords, sensor_IMU_indices)
    
    % Assemble initial state vector
    x_init = [q_init; u_init; tau_init];
    P_init = eye(length(x_init)); % Initial process covariance
    
    % Create IEKF structure
    IEKF = struct;
    Dx = numel(x_init);
    assert(all(size(x_init) == [Dx, 1]));
    assert(all(size(P_init) == [Dx, Dx]));
    
    IEKF.Dx = Dx;
    IEKF.q_init = q_init;
    IEKF.u_init = u_init;
    IEKF.tau_init = tau_init;
    
    % Initialize storage arrays
    IEKF.x_preds = NaN(Dx, 0);
    IEKF.P_preds = NaN(Dx, Dx, 0);
    IEKF.x_upds = NaN(Dx, 0);
    IEKF.P_upds = NaN(Dx, Dx, 0);
    IEKF.x_updsIter = NaN(Dx, 0);
    IEKF.F_prev = NaN(Dx, Dx, 0);
    IEKF.L_prev = NaN(Dx, Dx, 0);
    
    % Process noise parameters
    stdJointTorque = ones(nCoords, 1); % Standard deviation for torques
    
    noise_var_gen_coor = zeros(nCoords, 1);
    noise_var_gen_vel = zeros(nCoords, 1);
    noise_var_joint_torque = stdJointTorque.^2;
    
    % Build process noise covariance matrix Q
    IEKF.Q = diag([noise_var_gen_coor; noise_var_gen_vel; noise_var_joint_torque]);
    
    % Build measurement noise covariance matrix R
    % Dynamically build R based on sensor_IMU_indices
    nSensorIMUs = length(sensor_IMU_indices);
    R_blocks = {};
    
    for i = 1:nSensorIMUs
        imu_idx = sensor_IMU_indices(i);
        gyro_field = sprintf('Noise_Cov_Gyro_%d', imu_idx);
        acc_field = sprintf('Noise_Cov_Acc_%d', imu_idx);
        
        if isfield(Covariances, gyro_field) && isfield(Covariances, acc_field)
            CovarianceGyro = Covariances.(gyro_field) ;
            CovarianceAcc = Covariances.(acc_field) ;
            R_blocks{end+1} = CovarianceGyro;
            R_blocks{end+1} = CovarianceAcc;
        else
            error('Covariance fields %s or %s not found', gyro_field, acc_field);
        end
    end
    
    IEKF.R = blkdiag(R_blocks{:});
    
    % Determine output dimension
    [numRowsY, ~] = size(IEKF.R);
    Dy = numRowsY;
    IEKF.Dy = Dy;
    
    % Initialize measurement-related storage
    IEKF.H_current = NaN(Dy, Dx, 0);
    IEKF.M_current = NaN(Dy, Dy, 0);
    IEKF.S_current = NaN(Dy, Dy, 0);
    IEKF.K_current = NaN(Dx, Dy, 0);
    IEKF.e_current = NaN(Dy, 0);
    IEKF.h_current = NaN(Dy, 0);
    IEKF.hat_y_localF = NaN(Dy, 0);
    
    % Time vector
    IEKF.T = [];
    
    % Initialize at t=0 (no measurements yet)
    IEKF.H_current(:,:,end+1) = zeros(Dy, Dx);
    IEKF.M_current(:,:,end+1) = zeros(Dy, Dy);
    IEKF.S_current(:,:,end+1) = zeros(Dy, Dy);
    IEKF.K_current(:,:,end+1) = zeros(Dx, Dy);
    IEKF.e_current(:,end+1) = zeros(Dy, 1);
    IEKF.h_current(:,end+1) = zeros(Dy, 1);
    IEKF.hat_y_localF(:,end+1) = zeros(Dy, 1);
    
    % Set initial state
    IEKF.x_preds(:,end+1) = x_init;
    IEKF.P_preds(:,:,end+1) = P_init;
    IEKF.x_upds(:,end+1) = x_init;
    IEKF.P_upds(:,:,end+1) = P_init;
    IEKF.x_updsIter(:,end+1) = x_init;
    IEKF.T(end+1) = 0;
    
    % Initialize virtual sensor structure dynamically
    vSensor = struct;
    
    for i = 1:nSensorIMUs
        imu_idx = sensor_IMU_indices(i);
        
        vSensor.(sprintf('IMU%d_AngVel', imu_idx)) = NaN(3, 0);
        vSensor.(sprintf('IMU%d_LinAcc', imu_idx)) = NaN(3, 0);
        vSensor.(sprintf('IMU%d_Gravity', imu_idx)) = NaN(3, 0);
        vSensor.(sprintf('IMU%d_AngVel', imu_idx))(:,end+1) = zeros(3, 1);
        vSensor.(sprintf('IMU%d_LinAcc', imu_idx))(:,end+1) = zeros(3, 1);
        vSensor.(sprintf('IMU%d_Gravity', imu_idx))(:,end+1) = zeros(3, 1);
    end
    
    vSensor.T = [];
    vSensor.T(end+1) = 0;
end