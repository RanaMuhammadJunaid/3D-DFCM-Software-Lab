function F = applyNeumannBCs3D(NeumannBCs, Nx, Ny, Nz, pValues,elements)
% applyNeumannBCs3D: calculate global F by NeumannBCs
%
% Input:
%   NeumannBCs: N x 7 matrix, [elemIDx, elemIDy, elemIDz, local_faceID, t_x, t_y, t_z]
%   Nx, Ny, Nz: number of elements in x, y, z
%   pValues:    Nx x Ny x Nz matrix, polynomial degree of elements.
%
% Output:
%   F:          ndof x 1 vector
dof_map = zeros(Nx, Ny, Nz);
ndof = 0;
p = 0.0;
for k = 1:Nz % z
    for j = 1:Ny % y
        for i = 1:Nx % x
            dof_map(i, j, k) = ndof + 1;
            p = pValues(i, j, k);
            ndof = ndof + 3 * (p+1.0)^3;
        end
    end
end
F = zeros(ndof, 1);
if isempty(NeumannBCs)
    return;
end

fprintf("\nApplying Neumann boundary conditions...");
for i = 1:size(NeumannBCs, 1)
    % --- Get info from input data ---
    elem_idx = NeumannBCs(i, 1);
    elem_idy = NeumannBCs(i, 2);
    elem_idz = NeumannBCs(i, 3);
    face_id  = NeumannBCs(i, 4);
    traction = NeumannBCs(i, 5:7)';  % [t_x; t_y; t_z]

    p = pValues(elem_idx, elem_idy, elem_idz);

    elementCoords = getElementCoordinates(elements, elem_idx, elem_idy, elem_idz);
    % --- Force in single element ---
    F_element = applyNeumannBC_SingleFace3D(p, face_id, traction,elementCoords);

    % --- Global F ---
    e_start = dof_map(elem_idx, elem_idy, elem_idz);
    num_dofs_element = 3 * (p + 1)^3;
    update_indices = (e_start) : (e_start + num_dofs_element - 1);

    %% !
    F(update_indices) = F(update_indices) + F_element;
end
fprintf("\nFinished application of Neumann boundary conditions.\n");
end

%--------------------- Local Helper Functions ---------------------------

function F_element = applyNeumannBC_SingleFace3D(p,local_faceID, traction,elementCoords)

num_nodes_1d = p + 1;
num_nodes_element = num_nodes_1d^3;
num_dofs_element = 3 * num_nodes_element;
F_element = zeros(num_dofs_element, 1);

[gauss_pts_1d, gauss_wts_1d] = lgwt(num_nodes_1d, -1, 1); % gauss correct

%gauss_pts_1d = [-1,-0.447213595499958,0.447213595499958,1];
%gauss_wts_1d = [1/6,5/6,5/6,1/6];

for i = 1:length(gauss_pts_1d)
    xi_gp = gauss_pts_1d(i);
    wt_i = gauss_wts_1d(i);

    for j = 1:length(gauss_pts_1d)
        eta_gp = gauss_pts_1d(j);
        wt_j = gauss_wts_1d(j);

        switch local_faceID
            case 5, ref_coord = [-1, xi_gp, eta_gp]; % -X face
            case 3, ref_coord = [ 1, xi_gp, eta_gp]; % +X face
            case 2, ref_coord = [xi_gp, -1, eta_gp]; % -Y face
            case 4, ref_coord = [xi_gp,  1, eta_gp]; % +Y face
            case 1, ref_coord = [xi_gp, eta_gp, -1]; % -Z face
            case 6, ref_coord = [xi_gp, eta_gp,  1]; % +Z face
            otherwise
                error('Invalid local_faceID. Must be between 1 and 6.');
        end
        [N_vals, dN_dxi, dN_deta, dN_dzeta] = hexaElementShapeFunctions(p, ref_coord(1), ref_coord(2), ref_coord(3));


        switch local_faceID
            case {3, 5} % eta-zeta plane
                dN_d_param1 = dN_deta;
                dN_d_param2 = dN_dzeta;
            case {2, 4} % xi-zeta plane
                dN_d_param1 = dN_dxi;
                dN_d_param2 = dN_dzeta;
            case {1, 6} % xi-eta plane
                dN_d_param1 = dN_dxi;
                dN_d_param2 = dN_deta;
        end


            dN_d_param1_geom = dN_d_param1(1:8);
            dN_d_param2_geom = dN_d_param2(1:8);

            %  [1x8] * [8x3] => [1x3]
            dr_d_param1 = dN_d_param1_geom' * elementCoords;
            dr_d_param2 = dN_d_param2_geom' * elementCoords;

            jacobian_dA = norm(cross(dr_d_param1, dr_d_param2)); % detJ(A) correct

            N_matrix = zeros(3, num_dofs_element);
            for n = 1:num_nodes_1d^3
                cols = (3*(n-1)+1):(3*n);
                N_matrix(:, cols) = eye(3) * N_vals(n);
            end
        % jacobian_dA = norm(cross(dr_d_param1, dr_d_param2));
        
        F_element = F_element + N_matrix' * traction * jacobian_dA * wt_i * wt_j;
    end
end
end

function elementCoords = getElementCoordinates(elements, targetIDX, targetIDY, targetIDZ)

foundIndex = find([elements.IDx] == targetIDX & ...
    [elements.IDy] == targetIDY & ...
    [elements.IDz] == targetIDZ);

if isempty(foundIndex)
    warning('element [%d, %d, %d] not found。', targetIDX, targetIDY, targetIDZ);
    elementCoords = [];
    return;
end

if numel(foundIndex) > 1
    foundIndex = foundIndex(1);
end
for node_counter = 1:8
    elementCoords(node_counter, :) = [elements(foundIndex).nodes(node_counter).x, ...
        elements(foundIndex).nodes(node_counter).y, ...
        elements(foundIndex).nodes(node_counter).z];
end
end

