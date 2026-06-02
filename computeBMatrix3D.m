function B = computeBMatrix3D(elementCoords, p, xi, eta, zeta)
    % for 3D(added zeta)
    %
    % Inputs:
    %   elementCoords - Coordinates of all nodes
    %   p - Polynomial degree
    %   xi, eta, zeta - Gauss point in natural coordinates
    % Outputs:
    %   B - Strain-Displacement matrix (6 x 3*numModes)

        % Get shape functions and their derivatives in 3D
        [~, dN_dxi, dN_deta, dN_dzeta] = hexaElementShapeFunctions(p, xi, eta, zeta);

        % Compute the Jacobian using corner nodes only
        J = computeJacobian3D(elementCoords(1:8, :), xi, eta, zeta);

        % Transform derivatives of shape functions to global coordinates
        dN_dxyz = J \ [dN_dxi'; dN_deta'; dN_dzeta']; % 3 x numModes

        % Initialize B matrix for 3D
        numModes = size(dN_dxi, 1); % Total number of modes (corner + edge + bubble)
        B = zeros(6, 3 * numModes);

        % Populate the B matrix
        for i = 1:numModes
            dN_dx = dN_dxyz(1, i); % Derivative w.r.t x
            dN_dy = dN_dxyz(2, i); % Derivative w.r.t y
            dN_dz = dN_dxyz(3, i); % Derivative w.r.t z

            % Assign to B matrix
            B(1, 3 * i - 2) = dN_dx;  % epsilon_xx
            B(2, 3 * i - 1) = dN_dy;  % epsilon_yy
            B(3, 3 * i    ) = dN_dz;  % epsilon_zz
            B(4, 3 * i - 2) = dN_dy;  % gamma_xy
            B(4, 3 * i - 1) = dN_dx;
            B(5, 3 * i - 1) = dN_dz;  % gamma_yz
            B(5, 3 * i    ) = dN_dy;
            B(6, 3 * i - 2) = dN_dz;  % gamma_xz
            B(6, 3 * i    ) = dN_dx;
        end
    
    % Optional debugging mode
    debugMode = false; % Set to true for debugging
    if debugMode
        disp("Gauss Point:");
        disp(['xi = ', num2str(xi), ', eta = ', num2str(eta)]);
        disp("B-matrix:");
        disp(B);
    end
end
