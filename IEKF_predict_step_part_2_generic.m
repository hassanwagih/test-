function IEKF = IEKF_predict_step_part_2_generic(IEKF, osimModel, state, t, str2, ...
    coordMapping, nCoords)
    % IEKF_PREDICT_STEP_PART_2_GENERIC - Extract predicted state after integration
    %
    % OPTIMIZED VERSION with automatic coordinate indexing
    %
    % Extracts q and u from the integrated state and propagates covariance
    % P = F*P*F' + L*Q*L'
    %
    % INPUTS:
    %   IEKF         - IEKF structure
    %   osimModel    - OpenSim model
    %   state        - State after integration
    %   t            - Time step index
    %   str2         - Debug flag ('y' for verbose output)
    %   coordMapping - Coordinate index mapping structure (NEW!)
    %   nCoords      - Number of coordinates
    %
    % OUTPUTS:
    %   IEKF - Updated IEKF structure with predicted state and covariance
    %
    % KEY CHANGES:
    %   - Uses coordMapping for automatic indexing
    %   - No more manual "+1" offsets needed
    
    import org.opensim.modeling.*;
    
    osimModel.realizeAcceleration(state);
    
    % Get predicted states from integrated EoM using AUTOMATIC mapping
    q_vec = state.getQ();
    u_vec = state.getU();
    
    q = zeros(nCoords, 1);
    u = zeros(nCoords, 1);
    
    for i = 1:nCoords
        % Use pre-computed mapping indices - ALWAYS CORRECT!
        q(i) = q_vec.get(coordMapping.qIdx(i));
        u(i) = u_vec.get(coordMapping.uIdx(i));
    end
    
    tau = IEKF.tau_prev; % Torques remain from previous step
    
    % Assemble state vector: x = [q; u; tau]
    x = [q; u; tau];
    
    % Get previous covariance
    P_prev = IEKF.P_upds(:,:,end);
    
    if str2 == 'y'
        disp('=== Predict Step 2: Covariance Propagation ===')
        disp('P_prev')
        disp(P_prev)
    end
    
    % Compute predicted state covariance matrix
    % P = F*P_prev*F' + L*Q*L'
    P_dynamics = IEKF.F_prev(:,:,end) * P_prev * IEKF.F_prev(:,:,end)';
    P_process = IEKF.L_prev(:,:,end) * IEKF.Q * IEKF.L_prev(:,:,end)';
    P = P_dynamics + P_process;
    
    if str2 == 'y'
        disp('Fprev * Pprev * Fprev^T (dynamics contribution): ')
        disp(P_dynamics)
        disp('Lprev * Q * Lprev^T (process noise): ')
        disp(P_process)
        disp('P_predicted = P_dynamics + P_process:')
        disp(P)
    end
    
    % Store predicted states
    IEKF.x_preds(:,end+1) = x;
    IEKF.P_preds(:,:,end+1) = P;
    IEKF.T(end+1) = t * IEKF.dTime;
    
    % Initialize update with prediction
    IEKF.x_upds(:,end+1) = x;
    IEKF.P_upds(:,:,end+1) = P;
    IEKF.x_updsIter(:,end+1) = x;
end