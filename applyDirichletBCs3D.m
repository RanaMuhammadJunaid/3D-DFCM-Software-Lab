%==========================================================================
% Author(s): Florian Seilersdorfer, Rana Muhammad Junaid, 
%            Abdullah Shakeel
%==========================================================================

function K_BCs = applyDirichletBCs3D(DirichletBCs, elements, penalty)

    % Input:
    % DirichletBCs ... matrix defining Dirichlet BCs (size: num_BCs x 7)
    %                  [elIDx, elIDy, elIDz, loc_faceID, u_x, u_y, u_z; 
    %                     ⋮       ⋮      ⋮        ⋮         ⋮     ⋮    ⋮ ]
    %                  u_i: 0 = free, 1 = fixed
    % elements ... structure array containing the elements
    % penalty ... penalty factor for BCs
    %
    % Output: 
    % K_BCs ... matrix for imposing the Dirichlet BCs via penalty method

    fprintf("\nApplying Dirichlet boundary conditions ...");
    
    % get total number of dofs
    ndof = 0;
    for i = 1:length(elements)
        ndof = ndof + 3 * (elements(i).p + 1)^3;
    end
    
    % inititalize bc matrix with zeros
    K_BCs = zeros(ndof, ndof);

    % get number of Dirichlet bcs
    n_DirichletBCs = size(DirichletBCs, 1);

    % loop over Dirichlet BCs
    for bc = 1:n_DirichletBCs
        % extract information from DirichletBCs
        % element IDs
        elIDx = DirichletBCs(bc, 1);
        elIDy = DirichletBCs(bc, 2);
        elIDz = DirichletBCs(bc, 3);
        % local face ID (according to the element convention)
        loc_faceID = DirichletBCs(bc, 4);
        % fixed dofs (0 = free, 1 = fixed)
        fixed_dofs = DirichletBCs(bc, 5:7);
        
        % search for specified element
        element = search_element(elIDx, elIDy, elIDz, elements);
        % get polynomial degree of the element
        p = element.p;
        % compute element dofs per edge and face
        ndof_edge = 3 * (p - 1);
        ndof_face = 3 * (p - 1)^2;

        % get local IDs of connected nodes and edges (consistent numbering!)
        switch loc_faceID
            case 1 % bottom face
                connected_nodes = [1, 2, 3, 4];
                connected_edges = [1, 2, 3, 4];
            case 2 % 1st side face
                connected_nodes = [1, 2, 5, 6];
                connected_edges = [1, 5, 6, 9];
            case 3 % 2nd side face
                connected_nodes = [2, 3, 6, 7];
                connected_edges = [2, 6, 7, 10];
            case 4 % 3rd side face
                connected_nodes = [3, 4, 7, 8];
                connected_edges = [3, 7, 8, 11];
            case 5 % 4th side face
                connected_nodes = [1, 4, 5, 8];
                connected_edges = [4, 5, 8, 12];
            case 6 % top face
                connected_nodes = [5, 6, 7, 8];
                connected_edges = [9, 10, 11, 12];
        end

        % get dofs to be fixed and fix them
        % ====== displacements in x
        if fixed_dofs(1) == 1 % check if discplacements in x are fixed
            % === nodal dofs
            % loop over connected nodes
            for node = connected_nodes
                % get dof that has to be fixed 
                dof_to_be_fixed = element.nodes(node).dofs(1);
                % fix that dof
                K_BCs(dof_to_be_fixed, dof_to_be_fixed) = penalty;
            end
            % === edge dofs
            % loop over connected edges
            for edge = connected_edges
                % loop over dofs per edge
                for i_dof = 1:3:ndof_edge
                    % get dof that has to be fixed
                    dof_to_be_fixed = element.edges(edge).dofs(i_dof);
                    % fix that dof
                    K_BCs(dof_to_be_fixed, dof_to_be_fixed) = penalty;
                 end
            end
            % === face dofs
            % loop over dofs per face
            for i_dof = 1:3:ndof_face
                % get dof to be fixed
                dof_to_be_fixed = element.faces(loc_faceID).dofs(i_dof);
                % fix that dof
                K_BCs(dof_to_be_fixed, dof_to_be_fixed) = penalty;
            end
        end

        % ====== displacements in y
        if fixed_dofs(2) == 1 % check if discplacements in y are fixed
            % === nodal dofs
            % loop over connected nodes
            for node = connected_nodes
                % get dof that has to be fixed 
                dof_to_be_fixed = element.nodes(node).dofs(2);
                % fix that dof
                K_BCs(dof_to_be_fixed, dof_to_be_fixed) = penalty;
            end
            % === edge dofs
            % loop over connected edges
            for edge = connected_edges
                % loop over dofs per edge
                for i_dof = 2:3:ndof_edge
                    % get dof that has to be fixed
                    dof_to_be_fixed = element.edges(edge).dofs(i_dof);
                    % fix that dof
                    K_BCs(dof_to_be_fixed, dof_to_be_fixed) = penalty;
                 end
            end
            % === face dofs
            % loop over dofs per face
            for i_dof = 2:3:ndof_face
                % get dof to be fixed
                dof_to_be_fixed = element.faces(loc_faceID).dofs(i_dof);
                % fix that dof
                K_BCs(dof_to_be_fixed, dof_to_be_fixed) = penalty;
            end
        end

        % ====== displacements in z
        if fixed_dofs(3) == 1 % check if discplacements in z are fixed
            % === nodal dofs
            % loop over connected nodes
            for node = connected_nodes
                % get dof that has to be fixed 
                dof_to_be_fixed = element.nodes(node).dofs(3);
                % fix that dof
                K_BCs(dof_to_be_fixed, dof_to_be_fixed) = penalty;
            end
            % === edge dofs
            % loop over connected edges
            for edge = connected_edges
                % loop over dofs per edge
                for i_dof = 3:3:ndof_edge
                    % get dof that has to be fixed
                    dof_to_be_fixed = element.edges(edge).dofs(i_dof);
                    % fix that dof
                    K_BCs(dof_to_be_fixed, dof_to_be_fixed) = penalty;
                 end
            end
            % === face dofs
            % loop over dofs per face
            for i_dof = 3:3:ndof_face
                % get dof to be fixed
                dof_to_be_fixed = element.faces(loc_faceID).dofs(i_dof);
                % fix that dof
                K_BCs(dof_to_be_fixed, dof_to_be_fixed) = penalty;
            end
        end
    end

    fprintf("\nFinsished application of Dirichlet boundary conditions.\n");

end

% ----- local helpers -----
function element = search_element(elIDx, elIDy, elIDz, elements)

    % Input: 
    % elIDx, elIDy, elIDz ... IDs to uniquely identify an element
    % elements ... structure array containing the elements
    % 
    % Output:
    % element ... element (as structure) with specified IDs

    % loop over elements array
    for i = 1:length(elements)
        % extract current element
        element = elements(i);
        % check if current element is the one searched for
        if element.IDx == elIDx && element.IDy == elIDy && element.IDz == elIDz
            return % return from function if current element is the one searched for
        end
    end
    
    % set element to zero if searched element was not found (this will
    % cause the code to fail)
    element = 0;
    
    % print error to the console if searched element was not found
    fprintf("\nERROR: element with ID (%d, %d, %d) was not found!!!\n", elIDx, elIDy, elIDz);

end