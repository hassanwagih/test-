function IEKF = IEKF_predict_step_part_1_generic(IEKF, osimModel, state, torqueGens, ...
    t, str2, coords, coordMapping, nCoords)
    % IEKF_PREDICT_STEP_PART_1_GENERIC - Compute dynamics Jacobian (F matrix)
    %
    % OPTIMIZED VERSION with automatic coordinate indexing
    %
    % Computes the linearized dynamics F = df/dx via finite differences
    % where x = [q; u; tau] and f = [qdot; udot; taudot]
    %
    % INPUTS:
    %   IEKF        - IEKF structure
    %   osimModel   - OpenSim model
    %   state       - Current state
    %   torqueGens  - Cell array of torque generators
    %   t           - Time step index
    %   str2        - Debug flag ('y' for verbose output)
    %   coords      - Cell array of coordinates
    %   coordMapping - Coordinate index mapping structure (NEW!)
    %   nCoords     - Number of coordinates
    %
    % OUTPUTS:
    %   IEKF - Updated IEKF structure with F_prev and L_prev
    %
    % KEY CHANGES:
    %   - Uses coordMapping instead of manual coordIndex offsets
    %   - Optimized Jacobian computation with pre-allocation
    %   - Reduced state copying
    
    import org.opensim.modeling.*;
    
    % Extract previous states
    IEKF.q_prev = IEKF.x_upds(1:nCoords, end);
    IEKF.u_prev = IEKF.x_upds(nCoords+1:2*nCoords, end);
    IEKF.tau_prev = IEKF.x_upds(2*nCoords+1:3*nCoords, end);
    
    % Set previous values of states
    for i = 1:nCoords
        coords{i}.setValue(state, IEKF.q_prev(i));
        coords{i}.setSpeedValue(state, IEKF.u_prev(i));
        torqueGens{i}.setValue(IEKF.tau_prev(i));
    end
    
    % Realize acceleration stage
    osimModel.realizeAcceleration(state);
    
    % Get derivatives using AUTOMATIC indexing from coordMapping
    qDotStates = state.getQDot();
    uDotStates = state.getUDot();
    
    QDot = zeros(nCoords, 1);
    UDot = zeros(nCoords, 1);
    
    for i = 1:nCoords
        % Use pre-computed mapping indices - NO MORE MANUAL OFFSETS!
        QDot(i) = qDotStates.get(coordMapping.qdotIdx(i));
        UDot(i) = uDotStates.get(coordMapping.udotIdx(i));
    end
    
    TauDot = zeros(nCoords, 1); % Torque derivatives assumed zero
    
    % Operating point for Jacobian
    q_set = IEKF.q_prev;
    u_set = IEKF.u_prev;
    tau_set = IEKF.tau_prev;
    
    OP = [q_set; u_set; tau_set];
    EvaluateOP = [QDot; UDot; TauDot];
    
    if str2 == 'y'
        disp('=== Predict Step 1: Operating Point ===')
        disp('Operating point = ')
        disp(OP)
        disp('EvaluateOP = ')
        disp(EvaluateOP)
    end
    
    % Jacobian computation via finite differences
    h = 1.e-8;  % Perturbation step size
    numStates = 3*nCoords;
    
    % Pre-allocate Jacobian for speed
    J = zeros(numStates, numStates);
    
    % Create perturbed state ONCE (reuse for all perturbations)
    stateToBePerturbed = State(state);
    
    % Compute each column of Jacobian
    for i = 1:numStates
        % Perturb one state variable
        OPperturb = OP;
        OPperturb(i) = OPperturb(i) + h;
        
        % Set ALL perturbed values efficiently
        % Determine which block we're perturbing (q, u, or tau)
        if i <= nCoords
            % Perturbing position q(i)
            for j = 1:nCoords
                coords{j}.setValue(stateToBePerturbed, OPperturb(j));
                coords{j}.setSpeedValue(stateToBePerturbed, OP(nCoords + j));
                torqueGens{j}.setValue(OP(2*nCoords + j));
            end
        elseif i <= 2*nCoords
            % Perturbing velocity u(i-nCoords)
            for j = 1:nCoords
                coords{j}.setValue(stateToBePerturbed, OP(j));
                coords{j}.setSpeedValue(stateToBePerturbed, OPperturb(nCoords + j));
                torqueGens{j}.setValue(OP(2*nCoords + j));
            end
        else
            % Perturbing torque tau(i-2*nCoords)
            for j = 1:nCoords
                coords{j}.setValue(stateToBePerturbed, OP(j));
                coords{j}.setSpeedValue(stateToBePerturbed, OP(nCoords + j));
                torqueGens{j}.setValue(OPperturb(2*nCoords + j));
            end
        end
        
        % Realize and get perturbed derivatives
        osimModel.realizeAcceleration(stateToBePerturbed);
        
        QDotPerturb_vec = stateToBePerturbed.getQDot();
        UDotPerturb_vec = stateToBePerturbed.getUDot();
        
        QDotPerturb = zeros(nCoords, 1);
        UDotPerturb = zeros(nCoords, 1);
        
        for j = 1:nCoords
            % Use automatic mapping - ALWAYS CORRECT!
            QDotPerturb(j) = QDotPerturb_vec.get(coordMapping.qdotIdx(j));
            UDotPerturb(j) = UDotPerturb_vec.get(coordMapping.udotIdx(j));
        end
        
        TauDotPerturb = zeros(nCoords, 1);
        
        % Compute Jacobian column (finite difference approximation)
        dQdot = (QDotPerturb - QDot) / h;
        dUdot = (UDotPerturb - UDot) / h;
        dTaudot = (TauDotPerturb - TauDot) / h;
        
        J(:, i) = [dQdot; dUdot; dTaudot];
    end
    
    % Clean up numerical noise (round to 7 decimal places)
    J = round(J, 7);
    F_continuous = J;
    
    if str2 == 'y'
        disp('F_continuous = ')
        disp(F_continuous)
    end
    
    % Discretize using matrix exponential: F_discrete = exp(F_continuous * dt)
    F_discrete = expm(F_continuous * IEKF.dTime);
    
    if str2 == 'y'
        disp('F_discrete = IEKF.F_prev =')
        disp(F_discrete)
    end
    
    IEKF.F_prev(:,:,end+1) = F_discrete;
    
    % Process noise Jacobian (identity for standard formulation)
    L_continuous = eye(3*nCoords);
    L_discrete = expm(L_continuous * IEKF.dTime);
    IEKF.L_prev(:,:,end+1) = L_discrete;
end