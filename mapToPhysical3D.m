%==========================================================================
% Author(s): Florian Seilersdorfer
%==========================================================================

function gp_global = mapToPhysical3D(xi, eta, zeta, cornerCoords)

    % Maps natural coordinates (xi, eta, zeta) to global coordinates (x, y, z)

    % Input:
    % xi, eta, zeta ... natural coordinates of gauss point
    % cornerCoords ... coordinates of the corner nodes of the element
    %                  [x1, y1, z1; ...
    %                    ⋮   ⋮    ⋮
    %                   x8, y8, z8]
    %
    % Output:
    % gp_global ... global (physical) coordinates of the gauss point
    %               [x, y, z]

    % compute nodal shape functions
    N = hexaElementShapeFunctions(1, xi, eta, zeta);
    
    % initialize with zeros
    gp_global = zeros(1, 3);

    % compute physical coordinates
    % x = ∑ x_i * N_i(ξ, η, ζ)
    for i = 1:8
        gp_global = gp_global + cornerCoords(i,:) * N(i);
    end

end