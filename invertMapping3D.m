% Created: June 17, 2025 | Author: Atalay Ceber

function [xi, eta, zeta] = invertMapping3D(xyz_global, elementCoords)

    % Newton-Raphson method to find (xi, eta, zeta) for a given global point
    % xyz_global: 1x3 target point [x, y, z]
    % elementCoords: 8x3 matrix of nodal coordinates of the hexahedral element

    tol = 1e-10;
    max_iter = 30;
    xi_eta_zeta = [0; 0; 0]; % Initial guess at center of reference cube

    for iter = 1:max_iter
        xi     = xi_eta_zeta(1);
        eta    = xi_eta_zeta(2);
        zeta   = xi_eta_zeta(3);

        % Evaluate shape function derivatives at current guess
        %[~, dN_dxi, dN_deta, dN_dzeta] = nodalShapeFunctions_3D(xi, eta, zeta);
        %[~, dN_dxi, dN_deta, dN_dzeta] = nodalShapeFunctions_3D(xi, eta, zeta);

        % Compute Jacobian
        J = computeJacobian3D(elementCoords, xi, eta, zeta); % should return 3x3

        % Map current (xi, eta, zeta) to physical space
        mapped = mapToPhysical3D(xi, eta, zeta, elementCoords);

        % Residual
        F = mapped(:) - xyz_global(:);

        % Check for convergence
        if norm(F) < tol
            break;
        end

        % Newton-Raphson step
        delta = J \ F;
        xi_eta_zeta = xi_eta_zeta - delta;
    end

    xi   = xi_eta_zeta(1);
    eta  = xi_eta_zeta(2);
    zeta = xi_eta_zeta(3);
end