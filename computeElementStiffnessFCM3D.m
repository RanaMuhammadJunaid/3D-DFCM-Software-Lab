%==========================================================================
% Author(s): Florian Seilersdorfer
%==========================================================================

function [K_element, voidGaussPoints, validGaussPoints, refinedCells, vol] = ...
                     computeElementStiffnessFCM3D(elementCoords, p, D, voidFunction, max_depth, visualize)

    % Input:
    % elementCoords ... matrix containing the corner node coordinates of an
    %                   element
    %                   [x1, y1, z1; ...
    %                     ⋮   ⋮
    %                    x8, y8, z8]
    % p ... polynomial degree of the element
    % D ... material matrix (size: 6x6)
    % voidFunction ... function handle that returns either 1 (= void)
    %                  or 0 (= solid material) 
    % max_depth ... maximum depth for the octree refinement
    % visualize ... boolean flag to control if the sub-cells are
    %               visually drawn
    %
    % Output:
    % K_element ... element stiffness matrix 
    %               (size: 3*(p+1)^3 x 3*(p+1)^3)
    % voidGaussPoints ... GPs inside void in physical coordinates 
    % validGaussPoints ... GPs inside solid material in physical
    %                      coordinates
    % refinedCells ... cell array containing the refined cells
    %                  refinedCells{i} = [xi_n1, yi_n1, zi_n1; ...; xi_n4, yi_n4, zi_n4]
    % volume ... (solid) volume of the finite cell
    
    % initialize cell stiffness matrix with zeroes
    numModes = (p + 1)^3;
    K_element = zeros(3 * numModes, 3 * numModes);

    % initialize (solid) element volume with 0.0
    vol = 0.0;
    
    % initialize empty arrays for storing element GPs
    voidGaussPoints = [];
    validGaussPoints = [];

    % initialize empty cell array for storing refined element cells
    refinedCells = {};
    
    % check if element is cut (if cut, cut_status = true)
    cut_status = check_cut_status3D(elementCoords, voidFunction);

    % obtain GPs and weights
    gaussOrder = p + 1;
    [xi, w] = gaussQuadrature(gaussOrder);

    % case distinction 
    % case 1: fully void element (cut_status = false AND all corner node lie in void)
    if ~cut_status && voidFunction(elementCoords(1, 1), elementCoords(1, 2), elementCoords(1, 3)) == true ...
                   && voidFunction(elementCoords(2, 1), elementCoords(2, 2), elementCoords(2, 3)) == true ...
                   && voidFunction(elementCoords(3, 1), elementCoords(3, 2), elementCoords(3, 3)) == true ...
                   && voidFunction(elementCoords(4, 1), elementCoords(4, 2), elementCoords(4, 3)) == true ...
                   && voidFunction(elementCoords(5, 1), elementCoords(5, 2), elementCoords(5, 3)) == true ...
                   && voidFunction(elementCoords(6, 1), elementCoords(6, 2), elementCoords(6, 3)) == true ...
                   && voidFunction(elementCoords(7, 1), elementCoords(7, 2), elementCoords(7, 3)) == true ...
                   && voidFunction(elementCoords(8, 1), elementCoords(8, 2), elementCoords(8, 3)) == true
        
        % set stabilization parameter
        alpha = 1e-8;

        for i = 1:length(xi)
            for j = 1:length(xi)
                for k = 1:length(xi)
                    
                    % obtain GP coordinates
                    xi_GP = xi(k); 
                    eta_GP = xi(j);
                    zeta_GP = xi(i);
                    
                    % evaluate B-matrix at current GP
                    B = computeBMatrix3D(elementCoords, p, xi_GP, eta_GP, zeta_GP);
                    
                    % evaluate Jacobian determinant at current GP
                    detJ = det( computeJacobian3D(elementCoords, xi_GP, eta_GP, zeta_GP) );
                    
                    % update cell stiffness matrix and cell (solid) volume
                    K_element = K_element + alpha * (B' * D * B) * detJ * w(i) * w(j) * w(k);
                    vol = vol + alpha * detJ * w(i) * w(j) * w(k); %%% ask if the alpha here is correct!!!
                    
                    % map current GP to physical space and append it to the array for void GPs
                    gp = mapToPhysical3D(xi_GP, eta_GP, zeta_GP, elementCoords);
                    voidGaussPoints = [voidGaussPoints; gp];

                end
            end
        end
        
        % append nodal coordinates to refined cells
        refinedCells = {elementCoords};

        return;
    
    end
    
    % case 2: fully solid element
    if ~cut_status

        for i = 1:length(xi)
            for j = 1:length(xi)
                for k = 1:length(xi)

                    % obtain GP coordinates
                    xi_GP = xi(k); 
                    eta_GP = xi(j);
                    zeta_GP = xi(i);
                    
                    % evaluate B-matrix at current GP
                    B = computeBMatrix3D(elementCoords, p, xi_GP, eta_GP, zeta_GP);
                    
                    % evaluate Jacobian determinant at current GP
                    detJ = det( computeJacobian3D(elementCoords, xi_GP, eta_GP, zeta_GP) );
                    
                    % update cell stiffness matrix and cell (solid) volume
                    K_element = K_element + (B' * D * B) * detJ * w(i) * w(j) * w(k);
                    vol = vol + detJ * w(i) * w(j) * w(k);
                    
                    % map current GP to physical space and append it to the array for valid GPs
                    gp = mapToPhysical3D(xi_GP, eta_GP, zeta_GP, elementCoords);
                    validGaussPoints = [validGaussPoints; gp];

                end
            end
        end

        % append nodal coordinates to refined cells
        refinedCells = {elementCoords};

        return;

    end

    % case 3: cut element -> refine and integrate subcells
    if cut_status && max_depth > 0
        
        % refine cell and append refined cells
        octree = refineSingleElementOctree(elementCoords, max_depth, voidFunction);
        refinedCells = octree.elements;
        
        % loop over refined cells
        for l = 1:length(octree.elements)

            subcell = octree.elements{l};

            for i = 1:length(xi)
                for j = 1:length(xi)
                    for k = 1:length(xi)

                        % obtain GP coordinates
                        xi_GP = xi(k); 
                        eta_GP = xi(j);
                        zeta_GP = xi(i);
                        
                        % map current GP to physical space
                        gp = mapToPhysical3D(xi_GP, eta_GP, zeta_GP, subcell);

                        % determine stabilization parameter (1 for material, 0 for void)
                        %alpha = double(~voidFunction(gp(1), gp(2), gp(3)));
                        if voidFunction(gp(1), gp(2), gp(3)) == 0
                            alpha = 1;
                        else
                            alpha = 1e-8;
                        end

                        % append GP to the corresponding array for GPs
                        if alpha < 1
                            voidGaussPoints = [voidGaussPoints; gp];
                        else
                            validGaussPoints = [validGaussPoints; gp];
                        end

                        % map GP back to parent coords
                        [xi_parent, eta_parent, zeta_parent] = invertMapping3D(gp, elementCoords);
                        
                        % evaluate B-matrix at current GP
                        B = computeBMatrix3D(elementCoords, p, xi_parent, eta_parent, zeta_parent);
                        
                        % compute Jacobian determinant
                        detJ_subcell = det( computeJacobian3D(subcell, xi_GP, eta_GP, zeta_GP) );

                        % update cell stiffness matrix and cell (solid) volume
                        K_element = K_element + alpha * (B' * D * B) * detJ_subcell * w(i) * w(j) * w(k);
                        vol = vol + alpha * detJ_subcell * w(i) * w(j) * w(k);

                    end
                end
            end

        end

    end


end