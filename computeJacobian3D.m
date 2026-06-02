function J = computeJacobian3D(elementCoords, xi, eta, zeta)
    % COMPUTEJACOBIAN3D - Computes the 3x3 Jacobian matrix for an 8-node
    % hexahedral (brick) element at a given parametric point (xi, eta, zeta).
    %
    % Inputs:
    %   elementCoords - 8x3 matrix of real-world node coordinates
    %                   (each row: [x_i, y_i, z_i] for i = 1 to 8)
    %   xi, eta, zeta - Reference coordinates in [-1, 1]
    %
    % Output:
    %   J - 3x3 Jacobian matrix
    
    % Compute nodal shape function derivatives at (xi, eta, zeta)
    [~, dN_dxi, dN_deta, dN_dzeta] = hexaElementShapeFunctions(1, xi, eta, zeta);

    % Prepare to compute the Jacobian matrix J:
    % Each row: x, y, z directions
    % Each column: ∂/∂ξ, ∂/∂η, ∂/∂ζ
    J = zeros(3, 3);
    
    % Loop over each node (1 to 8)
    for i = 1:8
        % Multiply shape function derivatives by the node coordinates
        % This computes ∂x/∂ξ, ∂x/∂η, ∂x/∂ζ, and similarly for y and z
        J(1,1) = J(1,1) + dN_dxi(i)   * elementCoords(i,1);  % ∂x/∂ξ
        J(1,2) = J(1,2) + dN_deta(i)  * elementCoords(i,1);  % ∂x/∂η
        J(1,3) = J(1,3) + dN_dzeta(i) * elementCoords(i,1);  % ∂x/∂ζ
        
        J(2,1) = J(2,1) + dN_dxi(i)   * elementCoords(i,2);  % ∂y/∂ξ
        J(2,2) = J(2,2) + dN_deta(i)  * elementCoords(i,2);  % ∂y/∂η
        J(2,3) = J(2,3) + dN_dzeta(i) * elementCoords(i,2);  % ∂y/∂ζ
        
        J(3,1) = J(3,1) + dN_dxi(i)   * elementCoords(i,3);  % ∂z/∂ξ
        J(3,2) = J(3,2) + dN_deta(i)  * elementCoords(i,3);  % ∂z/∂η
        J(3,3) = J(3,3) + dN_dzeta(i) * elementCoords(i,3);  % ∂z/∂ζ
    end
end
