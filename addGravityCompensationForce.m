function osimModel = addGravityCompensationForce(osimModel)
    % ADDGRAVITYCOMPENSATIONFORCE - Add fixed upward force to counteract gravity
    %
    % This function adds a constant upward force at the thorax to prevent
    % the upper extremity model from collapsing under gravity. The force
    % magnitude equals the total model weight.
    %
    % INPUTS:
    %   osimModel - OpenSim Model object
    %
    % OUTPUTS:
    %   osimModel - Modified model with gravity compensation force
    
    import org.opensim.modeling.*;
    
    % Get thorax body
    thorax = osimModel.getBodySet().get('thorax');
    
    % Calculate total model mass
    bodySet = osimModel.getBodySet();
    totalMass = 0;
    for i = 0:bodySet.getSize()-1
        totalMass = totalMass + bodySet.get(i).getMass();
    end
    
    % Get gravity magnitude
    gravityVec = osimModel.getGravity();
    gravityMag = abs(gravityVec.get(1)); % Gravity in -Y direction
    
    % Total weight force needed to support the model
    totalWeight = totalMass * gravityMag;
    
    fprintf('\n=== Adding Gravity Compensation Force ===\n');
    fprintf('Total model mass: %.3f kg\n', totalMass);
    fprintf('Gravity magnitude: %.3f m/s^2\n', gravityMag);
    fprintf('Compensation force: %.3f N (upward)\n', totalWeight);
    fprintf('Application point: Thorax center of mass\n');
    
    % Create a PrescribedForce
    gravCompForce = PrescribedForce();
    gravCompForce.setName('thorax_gravity_compensation');
    
    % Add force to model FIRST (before setting connections)
    osimModel.addForce(gravCompForce);
    
    % Now connect to thorax body frame
    % Get the full path to the thorax body
    thoraxPath = thorax.getAbsolutePathString();
    gravCompForce.connectSocket_frame(thorax);
    
    % Force applied at thorax center of mass (in body frame)
    thoraxCoM = thorax.getMassCenter();
    gravCompForce.setPointFunctions(...
        Constant(thoraxCoM.get(0)), ...
        Constant(thoraxCoM.get(1)), ...
        Constant(thoraxCoM.get(2)));
    
    % IMPORTANT: PrescribedForce in OpenSim interprets forces in the GROUND frame by default
    % So a constant (0, totalWeight, 0) will always point upward in global Y
    % This is exactly what we want!
    
    % Constant upward force
    % X = 0 (no lateral force)
    % Y = totalWeight (upward, opposing gravity)
    % Z = 0 (no anterior-posterior force)
    gravCompForce.setForceFunctions(...
        Constant(0), ...           % X direction
        Constant(totalWeight), ... % Y direction (upward)
        Constant(0));              % Z direction
    
    % Finalize connections so the model can be printed properly
    osimModel.finalizeConnections();
    
    fprintf('Successfully added compensation force!\n');
    fprintf('=========================================\n\n');
end