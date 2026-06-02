%==========================================================================
% Author(s): Florian Seilersdorfer
%==========================================================================

function [N, dN_dxi, dN_deta, dN_dzeta] = hexaElementShapeFunctions(p, xi, eta, zeta)
    
    % Generates shape functions and their derivatives for a 3D hexahedral element.
    % Inputs:
    %   p - Polynomial degree
    %   xi, eta, zeta - Gauss points in natural coordinates
    % Outputs:
    %   N - Shape functions
    %   dN_dxi, dN_deta, dN_dzeta - Shape function derivatives w.r.t. xi, eta and zeta

    % Number of shape functions
    numFuncs = (p + 1)^3;
    numPoints = length(xi);

    % Initialize arrays with zeros
    N = zeros(numFuncs, numPoints);
    dN_dxi = zeros(numFuncs, numPoints);
    dN_deta = zeros(numFuncs, numPoints);
    dN_dzeta = zeros(numFuncs, numPoints);

    % 1D shape functions
    [N_xi, dN_xi] = hierarchical_shape_functions_1D(p, xi);
    [N_eta, dN_eta] = hierarchical_shape_functions_1D(p, eta);
    [N_zeta, dN_zeta] = hierarchical_shape_functions_1D(p, zeta);
    
    % computing 3D shape functions by using tensor product

    % Nodal modes (consistent numbering)
    % shape functions
    % bottom nodes, counter-clockwise
    N(1, :) = N_xi(1, :) .* N_eta(1, :) .* N_zeta(1,:);
    N(2, :) = N_xi(2, :) .* N_eta(1, :) .* N_zeta(1,:);
    N(3, :) = N_xi(2, :) .* N_eta(2, :) .* N_zeta(1,:);
    N(4, :) = N_xi(1, :) .* N_eta(2, :) .* N_zeta(1,:); 
    % top nodes, counter-clockwise
    N(5, :) = N_xi(1, :) .* N_eta(1, :) .* N_zeta(2,:);
    N(6, :) = N_xi(2, :) .* N_eta(1, :) .* N_zeta(2,:);
    N(7, :) = N_xi(2, :) .* N_eta(2, :) .* N_zeta(2,:);
    N(8, :) = N_xi(1, :) .* N_eta(2, :) .* N_zeta(2,:);
    
    % derivatives w. r. t. xi
    % bottom nodes
    dN_dxi(1, :) = dN_xi(1, :) .* N_eta(1, :) .* N_zeta(1,:);
    dN_dxi(2, :) = dN_xi(2, :) .* N_eta(1, :) .* N_zeta(1,:);
    dN_dxi(3, :) = dN_xi(2, :) .* N_eta(2, :) .* N_zeta(1,:);
    dN_dxi(4, :) = dN_xi(1, :) .* N_eta(2, :) .* N_zeta(1,:);
    % top nodes
    dN_dxi(5, :) = dN_xi(1, :) .* N_eta(1, :) .* N_zeta(2,:);
    dN_dxi(6, :) = dN_xi(2, :) .* N_eta(1, :) .* N_zeta(2,:);
    dN_dxi(7, :) = dN_xi(2, :) .* N_eta(2, :) .* N_zeta(2,:);
    dN_dxi(8, :) = dN_xi(1, :) .* N_eta(2, :) .* N_zeta(2,:);
    
    % derivatives w. r. t. eta
    % bottom nodes
    dN_deta(1, :) = N_xi(1, :) .* dN_eta(1, :) .* N_zeta(1,:);
    dN_deta(2, :) = N_xi(2, :) .* dN_eta(1, :) .* N_zeta(1,:);
    dN_deta(3, :) = N_xi(2, :) .* dN_eta(2, :) .* N_zeta(1,:);
    dN_deta(4, :) = N_xi(1, :) .* dN_eta(2, :) .* N_zeta(1,:);
    % top nodes
    dN_deta(5, :) = N_xi(1, :) .* dN_eta(1, :) .* N_zeta(2,:);
    dN_deta(6, :) = N_xi(2, :) .* dN_eta(1, :) .* N_zeta(2,:);
    dN_deta(7, :) = N_xi(2, :) .* dN_eta(2, :) .* N_zeta(2,:);
    dN_deta(8, :) = N_xi(1, :) .* dN_eta(2, :) .* N_zeta(2,:);

    % derivatives w. r. t. zeta
    % bottom nodes
    dN_dzeta(1, :) = N_xi(1, :) .* N_eta(1, :) .* dN_zeta(1,:);
    dN_dzeta(2, :) = N_xi(2, :) .* N_eta(1, :) .* dN_zeta(1,:);
    dN_dzeta(3, :) = N_xi(2, :) .* N_eta(2, :) .* dN_zeta(1,:);
    dN_dzeta(4, :) = N_xi(1, :) .* N_eta(2, :) .* dN_zeta(1,:);
    % top nodes
    dN_dzeta(5, :) = N_xi(1, :) .* N_eta(1, :) .* dN_zeta(2,:);
    dN_dzeta(6, :) = N_xi(2, :) .* N_eta(1, :) .* dN_zeta(2,:);
    dN_dzeta(7, :) = N_xi(2, :) .* N_eta(2, :) .* dN_zeta(2,:);
    dN_dzeta(8, :) = N_xi(1, :) .* N_eta(2, :) .* dN_zeta(2,:);

    % edge modes (consistent numbering)
    count = 9; % Start after nodal modes
    for edge = 1:12 % 12 edges per element
        for k = 3:p+1 % for every edge, assign the p-1 modes
            % bottom edges (1-4)
            if edge == 1
                N(count, :) = N_xi(k, :) .* N_eta(1, :) .* N_zeta(1, :);
                dN_dxi(count, :) = dN_xi(k, :) .* N_eta(1, :) .* N_zeta(1, :);
                dN_deta(count, :) = N_xi(k, :) .* dN_eta(1, :) .* N_zeta(1, :);
                dN_dzeta(count, :) = N_xi(k, :) .* N_eta(1, :) .* dN_zeta(1, :);
            elseif edge == 2
                N(count, :) = N_xi(2, :) .* N_eta(k, :) .* N_zeta(1, :);
                dN_dxi(count, :) = dN_xi(2, :) .* N_eta(k, :) .* N_zeta(1, :);
                dN_deta(count, :) = N_xi(2, :) .* dN_eta(k, :) .* N_zeta(1, :);
                dN_dzeta(count, :) = N_xi(2, :) .* N_eta(k, :) .* dN_zeta(1, :);
            elseif edge == 3
                N(count, :) = N_xi(k, :) .* N_eta(2, :) .* N_zeta(1, :);
                dN_dxi(count, :) = dN_xi(k, :) .* N_eta(2, :) .* N_zeta(1, :);
                dN_deta(count, :) = N_xi(k, :) .* dN_eta(2, :) .* N_zeta(1, :);
                dN_dzeta(count, :) = N_xi(k, :) .* N_eta(2, :) .* dN_zeta(1, :);
            elseif edge == 4
                N(count, :) = N_xi(1, :) .* N_eta(k, :) .* N_zeta(1, :);
                dN_dxi(count, :) = dN_xi(1, :) .* N_eta(k, :) .* N_zeta(1, :);
                dN_deta(count, :) = N_xi(1, :) .* dN_eta(k, :) .* N_zeta(1, :);
                dN_dzeta(count, :) = N_xi(1, :) .* N_eta(k, :) .* dN_zeta(1, :);
            % upright edges (5-8)
            elseif edge == 5
                N(count, :) = N_xi(1, :) .* N_eta(1, :) .* N_zeta(k, :);
                dN_dxi(count, :) = dN_xi(1, :) .* N_eta(1, :) .* N_zeta(k, :);
                dN_deta(count, :) = N_xi(1, :) .* dN_eta(1, :) .* N_zeta(k, :);
                dN_dzeta(count, :) = N_xi(1, :) .* N_eta(1, :) .* dN_zeta(k, :);
            elseif edge == 6
                N(count, :) = N_xi(2, :) .* N_eta(1, :) .* N_zeta(k, :);
                dN_dxi(count, :) = dN_xi(2, :) .* N_eta(1, :) .* N_zeta(k, :);
                dN_deta(count, :) = N_xi(2, :) .* dN_eta(1, :) .* N_zeta(k, :);
                dN_dzeta(count, :) = N_xi(2, :) .* N_eta(1, :) .* dN_zeta(k, :);
            elseif edge == 7
                N(count, :) = N_xi(2, :) .* N_eta(2, :) .* N_zeta(k, :);
                dN_dxi(count, :) = dN_xi(2, :) .* N_eta(2, :) .* N_zeta(k, :);
                dN_deta(count, :) = N_xi(2, :) .* dN_eta(2, :) .* N_zeta(k, :);
                dN_dzeta(count, :) = N_xi(2, :) .* N_eta(2, :) .* dN_zeta(k, :);
            elseif edge == 8
                N(count, :) = N_xi(1, :) .* N_eta(2, :) .* N_zeta(k, :);
                dN_dxi(count, :) = dN_xi(1, :) .* N_eta(2, :) .* N_zeta(k, :);
                dN_deta(count, :) = N_xi(1, :) .* dN_eta(2, :) .* N_zeta(k, :);
                dN_dzeta(count, :) = N_xi(1, :) .* N_eta(2, :) .* dN_zeta(k, :);
            % top edges (9-12)
            elseif edge == 9
                N(count, :) = N_xi(k, :) .* N_eta(1, :) .* N_zeta(2, :);
                dN_dxi(count, :) = dN_xi(k, :) .* N_eta(1, :) .* N_zeta(2, :);
                dN_deta(count, :) = N_xi(k, :) .* dN_eta(1, :) .* N_zeta(2, :);
                dN_dzeta(count, :) = N_xi(k, :) .* N_eta(1, :) .* dN_zeta(2, :);
            elseif edge == 10
                N(count, :) = N_xi(2, :) .* N_eta(k, :) .* N_zeta(2, :);
                dN_dxi(count, :) = dN_xi(2, :) .* N_eta(k, :) .* N_zeta(2, :);
                dN_deta(count, :) = N_xi(2, :) .* dN_eta(k, :) .* N_zeta(2, :);
                dN_dzeta(count, :) = N_xi(2, :) .* N_eta(k, :) .* dN_zeta(2, :);
            elseif edge == 11
                N(count, :) = N_xi(k, :) .* N_eta(2, :) .* N_zeta(2, :);
                dN_dxi(count, :) = dN_xi(k, :) .* N_eta(2, :) .* N_zeta(2, :);
                dN_deta(count, :) = N_xi(k, :) .* dN_eta(2, :) .* N_zeta(2, :);
                dN_dzeta(count, :) = N_xi(k, :) .* N_eta(2, :) .* dN_zeta(2, :);
            elseif edge == 12
                N(count, :) = N_xi(1, :) .* N_eta(k, :) .* N_zeta(2, :);
                dN_dxi(count, :) = dN_xi(1, :) .* N_eta(k, :) .* N_zeta(2, :);
                dN_deta(count, :) = N_xi(1, :) .* dN_eta(k, :) .* N_zeta(2, :);
                dN_dzeta(count, :) = N_xi(1, :) .* N_eta(k, :) .* dN_zeta(2, :);
            end
            count = count + 1;
        end
    end

    % face modes (constistent numbering)
    for face = 1:6 % 6 faces per element
        for j = 3:p+1
            for i = 3:p+1 % for every face, assign the (p-1)^2 modes
                % bottom face
                if face == 1
                    N(count, :) = N_xi(i, :) .* N_eta(j, :) .* N_zeta(1,:);
                    dN_dxi(count, :) = dN_xi(i, :) .* N_eta(j, :) .* N_zeta(1,:);
                    dN_deta(count, :) = N_xi(i, :) .* dN_eta(j, :) .* N_zeta(1,:);
                    dN_dzeta(count, :) = N_xi(i, :) .* N_eta(j, :) .* dN_zeta(1,:);
                % side faces
                elseif face == 2
                    N(count, :) = N_xi(i, :) .* N_eta(1, :) .* N_zeta(j,:);
                    dN_dxi(count, :) = dN_xi(i, :) .* N_eta(1, :) .* N_zeta(j,:);
                    dN_deta(count, :) = N_xi(i, :) .* dN_eta(1, :) .* N_zeta(j,:);
                    dN_dzeta(count, :) = N_xi(i, :) .* N_eta(1, :) .* dN_zeta(j,:);
                elseif face == 3
                    N(count, :) = N_xi(2, :) .* N_eta(i, :) .* N_zeta(j,:);
                    dN_dxi(count, :) = dN_xi(2, :) .* N_eta(i, :) .* N_zeta(j,:);
                    dN_deta(count, :) = N_xi(2, :) .* dN_eta(i, :) .* N_zeta(j,:);
                    dN_dzeta(count, :) = N_xi(2, :) .* N_eta(i, :) .* dN_zeta(j,:);
                elseif face == 4
                    N(count, :) = N_xi(i, :) .* N_eta(2, :) .* N_zeta(j,:);
                    dN_dxi(count, :) = dN_xi(i, :) .* N_eta(2, :) .* N_zeta(j,:);
                    dN_deta(count, :) = N_xi(i, :) .* dN_eta(2, :) .* N_zeta(j,:);
                    dN_dzeta(count, :) = N_xi(i, :) .* N_eta(2, :) .* dN_zeta(j,:);
                elseif face == 5
                    N(count, :) = N_xi(1, :) .* N_eta(i, :) .* N_zeta(j,:);
                    dN_dxi(count, :) = dN_xi(1, :) .* N_eta(i, :) .* N_zeta(j,:);
                    dN_deta(count, :) = N_xi(1, :) .* dN_eta(i, :) .* N_zeta(j,:);
                    dN_dzeta(count, :) = N_xi(1, :) .* N_eta(i, :) .* dN_zeta(j,:);
                % top face
                elseif face == 6
                    N(count, :) = N_xi(i, :) .* N_eta(j, :) .* N_zeta(2,:);
                    dN_dxi(count, :) = dN_xi(i, :) .* N_eta(j, :) .* N_zeta(2,:);
                    dN_deta(count, :) = N_xi(i, :) .* dN_eta(j, :) .* N_zeta(2,:);
                    dN_dzeta(count, :) = N_xi(i, :) .* N_eta(j, :) .* dN_zeta(2,:);
                end
                count = count + 1;
            end
        end
    end

    % internal modes
    for k = 3:p+1
        for j = 3:p+1
            for i = 3:p+1 % for the internal, assign the (p-1)^3 modes
                N(count, :) = N_xi(i, :) .* N_eta(j, :) .* N_zeta(k, :);
                dN_dxi(count, :) = dN_xi(i, :) .* N_eta(j, :) .* N_zeta(k, :);
                dN_deta(count, :) = N_xi(i, :) .* dN_eta(j, :) .* N_zeta(k, :);
                dN_dzeta(count, :) = N_xi(i, :) .* N_eta(j, :) .* dN_zeta(k, :);
                count = count + 1;
            end
        end
    end

end