function Flux_global = populate_flux_matrix_3D(Nx, Ny,Nz, p_values, element_dof_map, element_mesh)
    %using new numbering rules: follows [vertex, edge, face, inside sequence, 
    % nodes belongs to each counter-clockwise numbering
    
    % Populates the flux matrix Flux_global by detecting shared edges and booking flux terms.
    % Uses Legendre-based projection for interpolation applied separately for u_x and u_y.
    % Ensures counterclockwise (CCW) DOF ordering and updates diagonal (K_ii).

    % Compute total DOFs correctly (counting u_x and u_y together)
    total_dofs = sum(24 + 36*(p_values - 1) + 18*(p_values - 1).^2 +3*(p_values - 1).^3, 'all');
    %total_dofs=sum(3*(p_values - 1).^3,'all');
    Flux_global = zeros(total_dofs, total_dofs); % Initialize matrix

    % Initialize cache to store interpolation matrices and avoid redundant calculations
    interp_cache = containers.Map;

    % Loop over elements
    for h=1:Nz
        for s = 1:Ny
            for r = 1:Nx
                p1 = p_values(r, s, h); % Polynomial order of e(r,s,h)
                e1_start = element_dof_map(r, s, h) - 1; % Starting DOF of e(r,s,h)
                El1 = element_mesh(r, s, h); % Get element data
    
                %3D
                num_edge_dofs1 = 3 * (p1 - 1); %single edge num
                %El1_edge1_dofs = e1_start + 24 + 0*num_edge_dofs1 + (1:num_edge_dofs1);
                El1_edge2_dofs = e1_start + 24 + 1*num_edge_dofs1 + (1:num_edge_dofs1);
                El1_edge3_dofs = e1_start + 24 + 2*num_edge_dofs1 + (1:num_edge_dofs1);
                %El1_edge4_dofs = e1_start + 24 + 3*num_edge_dofs1 + (1:num_edge_dofs1);
                %El1_edge5_dofs = e1_start + 24 + 4*num_edge_dofs1 + (1:num_edge_dofs1);
                El1_edge6_dofs = e1_start + 24 + 5*num_edge_dofs1 + (1:num_edge_dofs1);
                El1_edge7_dofs = e1_start + 24 + 6*num_edge_dofs1 + (1:num_edge_dofs1);
                El1_edge8_dofs = e1_start + 24 + 7*num_edge_dofs1 + (1:num_edge_dofs1);
                El1_edge9_dofs = e1_start + 24 + 8*num_edge_dofs1 + (1:num_edge_dofs1);
                El1_edge10_dofs = e1_start + 24 + 9*num_edge_dofs1 + (1:num_edge_dofs1);
                El1_edge11_dofs = e1_start + 24 + 10*num_edge_dofs1 + (1:num_edge_dofs1);
                El1_edge12_dofs = e1_start + 24 + 11*num_edge_dofs1 + (1:num_edge_dofs1); 
                
                num_face_dofs1 = 3 * (p1 - 1)^2; %single face num
                e1_start=e1_start+24+36*(p1 - 1); %after all vertex+edges
                right_face_dofs = e1_start + 2*num_face_dofs1 + (1:num_face_dofs1); % face3 (right), after one face
                back_face_dofs = e1_start + 3*num_face_dofs1 + (1:num_face_dofs1); % face4 (back), after 3 faces
                top_face_dofs = e1_start + 5*num_face_dofs1 + (1:num_face_dofs1); % face6 (top), after 5 faces
    
                % ---- Define Right (El2) and Back (El3) and Top (El4) Neighbors ----
                if r < Nx
                    El2 = element_mesh(r+1, s, h); % Right Neighbor
                    p2 = p_values(r+1, s, h);
                    num_edge_dofs2 = 3 * (p2 - 1);
                    num_face_dofs2 = 3 * (p2 - 1)^2;
                    e2_start = element_dof_map(r+1, s, h) - 1;
                    %3D left face include edge 4 8 9 12
                    El2_edge4_dofs = e2_start + 24 + 3*num_edge_dofs2 + (1:num_edge_dofs2);
                    El2_edge5_dofs = e2_start + 24 + 4*num_edge_dofs2 + (1:num_edge_dofs2);
                    El2_edge8_dofs = e2_start + 24 + 7*num_edge_dofs2 + (1:num_edge_dofs2);
                    El2_edge12_dofs = e2_start + 24 + 11*num_edge_dofs2 + (1:num_edge_dofs2); 
    
                    left_face_dofs = e2_start + 24+36*(p2 - 1)+4*num_face_dofs2+(1:num_face_dofs2); % face5 (left), after 0 face
    
                    % Compute or retrieve interpolation matrix
                    key = sprintf('%d_%d', p1, p2);
                    if ~isKey(interp_cache, key)
                        if p1 ~= p2
                            interp_matrix = compute_interpolation_matrix3D(p1, p2);
                        else
                            interp_matrix = eye((p1+1)^2);
                        end
                    else
                        interp_matrix = interp_cache(key);
                    end
                    
                    % Apply Left-Right flux projection (Both `u_x` and `u_y`)
                    
                    right_combined_dofs = [El1.nodes(2).dofs, El1.nodes(3).dofs, El1.nodes(7).dofs, El1.nodes(6).dofs, ...
                        El1_edge2_dofs, El1_edge7_dofs, El1_edge10_dofs, El1_edge6_dofs, right_face_dofs];
                    left_combined_dofs = [El2.nodes(1).dofs, El2.nodes(4).dofs, El2.nodes(8).dofs, El2.nodes(5).dofs,... 
                        El2_edge4_dofs, El2_edge8_dofs, El2_edge12_dofs, El2_edge5_dofs, left_face_dofs];
                    
%     disp(length(right_combined_dofs));
%     disp(length(left_combined_dofs));
%     disp(1:3:length(right_combined_dofs));
%     disp(1:3:length(left_combined_dofs));

                    for k = 1:3:length(right_combined_dofs)
                        for m = 1:3:length(left_combined_dofs)
                            % Index in interpolation matrix
                            row = (k - 1)/3 + 1;
                            col = (m - 1)/3 + 1;
%                             disp(row); 
%                             disp(col);
%                             disp(interp_matrix);
                            if row <= size(interp_matrix,2) && col <= size(interp_matrix,1)

                            % Interpolation for u_x
                            Flux_global(right_combined_dofs(k), left_combined_dofs(m)) = Flux_global(right_combined_dofs(k), left_combined_dofs(m)) + interp_matrix(col,row);
                            Flux_global(left_combined_dofs(m), right_combined_dofs(k)) = Flux_global(left_combined_dofs(m), right_combined_dofs(k)) + interp_matrix(col,row);
                        
                            % Interpolation for u_y
                            Flux_global(right_combined_dofs(k+1), left_combined_dofs(m+1)) = Flux_global(right_combined_dofs(k+1), left_combined_dofs(m+1)) + interp_matrix(col,row);
                            Flux_global(left_combined_dofs(m+1), right_combined_dofs(k+1)) = Flux_global(left_combined_dofs(m+1), right_combined_dofs(k+1)) + interp_matrix(col,row);
    
                            % Interpolation for u_z
                            Flux_global(right_combined_dofs(k+2), left_combined_dofs(m+2)) = Flux_global(right_combined_dofs(k+2), left_combined_dofs(m+2)) + interp_matrix(col,row);
                            Flux_global(left_combined_dofs(m+2), right_combined_dofs(k+2)) = Flux_global(left_combined_dofs(m+2), right_combined_dofs(k+2)) + interp_matrix(col,row);
                            end
                        end
                    end
                end
    
                if s < Ny
                    El3 = element_mesh(r, s+1, h); % Back Neighbor
                    p3 = p_values(r, s+1, h);
                    num_edge_dofs3 = 3 * (p3 - 1);
                    e3_start = element_dof_map(r, s+1, h) - 1;
                    %bottom_edge_dofs_e3 = e3_start + 8 + (1:2*(p2-1)); % 2D Bottom edge of El3
                    El3_edge1_dofs = e3_start + 24 + 0*num_edge_dofs3 + (1:num_edge_dofs3);
                    El3_edge5_dofs = e3_start + 24 + 4*num_edge_dofs3 + (1:num_edge_dofs3);
                    El3_edge6_dofs = e3_start + 24 + 5*num_edge_dofs3 + (1:num_edge_dofs3); 
                    El3_edge9_dofs = e3_start + 24 + 8*num_edge_dofs3 + (1:num_edge_dofs3);
                        
                    num_face_dofs3 = 3 * (p3 - 1)^2; %single face num
                    front_face_dofs = e3_start + 24+36*(p3 - 1)+1*num_face_dofs3+(1:num_face_dofs3); % face2 (front), after 2 face
    
                    % Compute or retrieve interpolation matrix
                    key = sprintf('%d_%d', p1, p3);
                    if ~isKey(interp_cache, key)
                        if p1 ~= p3
                            interp_matrix = compute_interpolation_matrix3D(p1, p3);
                        else
                            interp_matrix = eye((p1+1)^2);
                        end
                    else
                        interp_matrix = interp_cache(key);
                    end
                    %disp("i am here, after damp"); disp(p1); disp(p2); disp(interp_matrix);
    
                    % Ensure CCW ordering: Reverse the top edge DOFs of bottom element
    %                 top_combined_dofs = sort_dofs([El1.node4.dof, top_edge_dofs, El1.node3.dof]); 
    %                 bottom_combined_dofs = sort_dofs([El3.node1.dof, bottom_edge_dofs_e3, El3.node2.dof]);
                    back_combined_dofs = [El1.nodes(4).dofs, El1.nodes(3).dofs, El1.nodes(7).dofs, El1.nodes(8).dofs,...
                        El1_edge3_dofs, El1_edge7_dofs, El1_edge11_dofs, El1_edge8_dofs, back_face_dofs];
                    front_combined_dofs = [El3.nodes(1).dofs, El3.nodes(2).dofs, El3.nodes(6).dofs, El3.nodes(5).dofs,... 
                        El3_edge1_dofs, El3_edge6_dofs, El3_edge9_dofs, El3_edge5_dofs, front_face_dofs];
    
                    % Apply Front-Back flux projection (Both `u_x` and `u_y`)col
                    for k = 1:3:length(back_combined_dofs)
                        for m = 1:3:length(front_combined_dofs)
                            % Index in interpolation matrix
                            row = (k - 1)/3 + 1;
                            col = (m - 1)/3 + 1;
                            if row <= size(interp_matrix,2) && col <= size(interp_matrix,1)
                            % Interpolation for u_x
                            Flux_global(back_combined_dofs(k), front_combined_dofs(m)) = Flux_global(back_combined_dofs(k), front_combined_dofs(m)) + interp_matrix(col,row);
                            Flux_global(front_combined_dofs(m), back_combined_dofs(k)) = Flux_global(front_combined_dofs(m), back_combined_dofs(k)) + interp_matrix(col,row);
                        
                            % Interpolation for u_y
                            Flux_global(back_combined_dofs(k+1), front_combined_dofs(m+1)) = Flux_global(back_combined_dofs(k+1), front_combined_dofs(m+1)) + interp_matrix(col,row);
                            Flux_global(front_combined_dofs(m+1), back_combined_dofs(k+1)) = Flux_global(front_combined_dofs(m+1), back_combined_dofs(k+1)) + interp_matrix(col,row);
    
                            % Interpolation for u_z
                            Flux_global(back_combined_dofs(k+2), front_combined_dofs(m+2)) = Flux_global(back_combined_dofs(k+2), front_combined_dofs(m+2)) + interp_matrix(col,row);
                            Flux_global(front_combined_dofs(m+2), back_combined_dofs(k+2)) = Flux_global(front_combined_dofs(m+2), back_combined_dofs(k+2)) + interp_matrix(col,row);
                            end
                        end
                    end
                end
                if h < Nz
                    El4 = element_mesh(r, s, h+1); % Top Neighbor
                    p4 = p_values(r, s, h+1);
                    num_edge_dofs4 = 3 * (p4 - 1);
                    e4_start = element_dof_map(r, s, h+1) - 1;
                    %bottom_edge_dofs_e3 = e3_start + 8 + (1:2*(p2-1)); % 2D Bottom edge of El3
                    El4_edge1_dofs = e4_start + 24 + 0*num_edge_dofs4 + (1:num_edge_dofs4);
                    El4_edge2_dofs = e4_start + 24 + 1*num_edge_dofs4 + (1:num_edge_dofs4);
                    El4_edge3_dofs = e4_start + 24 + 2*num_edge_dofs4 + (1:num_edge_dofs4);
                    El4_edge4_dofs = e4_start + 24 + 3*num_edge_dofs4 + (1:num_edge_dofs4); 
    
                    num_face_dofs4 = 3 * (p4 - 1)^2; %single face num
                    bottom_face_dofs = e4_start + 24+36*(p4 - 1)+0*num_face_dofs4+(1:num_face_dofs4); % face1 (bottom), after 4 face
    
                    % Compute or retrieve interpolation matrix
                    key = sprintf('%d_%d', p1, p4);
                    if ~isKey(interp_cache, key)
                        if p1 ~= p4
                            interp_matrix = compute_interpolation_matrix3D(p1, p4);
                        else
                            interp_matrix = eye((p1+1)^2);
                        end
                    else
                        interp_matrix = interp_cache(key);
                    end
                    %disp("i am here, after damp"); disp(p1); disp(p2); disp(interp_matrix);
    
                   top_combined_dofs = [El1.nodes(5).dofs, El1.nodes(6).dofs, El1.nodes(7).dofs, El1.nodes(8).dofs,...
                        El1_edge9_dofs, El1_edge10_dofs, El1_edge11_dofs, El1_edge12_dofs, top_face_dofs];
                    bottom_combined_dofs = [El4.nodes(1).dofs, El4.nodes(2).dofs, El4.nodes(3).dofs, El4.nodes(4).dofs,...
                        El4_edge1_dofs, El4_edge2_dofs, El4_edge3_dofs, El4_edge4_dofs, bottom_face_dofs];
    
                    % Apply Bottom-Top flux projection (Both `u_x` and `u_y`)
                    for k = 1:3:length(top_combined_dofs)
                        for m = 1:3:length(bottom_combined_dofs)
                            % Index in interpolation matrix
                            row = (k - 1)/3 + 1;
                            col = (m - 1)/3 + 1;
                            if row <= size(interp_matrix,2) && col <= size(interp_matrix,1)
                            % Interpolation for u_x
                            Flux_global(top_combined_dofs(k), bottom_combined_dofs(m)) = Flux_global(top_combined_dofs(k), bottom_combined_dofs(m)) + interp_matrix(col,row);
                            Flux_global(bottom_combined_dofs(m), top_combined_dofs(k)) = Flux_global(bottom_combined_dofs(m), top_combined_dofs(k)) + interp_matrix(col,row);
                        
                            % Interpolation for u_y
                            Flux_global(top_combined_dofs(k+1), bottom_combined_dofs(m+1)) = Flux_global(top_combined_dofs(k+1), bottom_combined_dofs(m+1)) + interp_matrix(col,row);
                            Flux_global(bottom_combined_dofs(m+1), top_combined_dofs(k+1)) = Flux_global(bottom_combined_dofs(m+1), top_combined_dofs(k+1)) + interp_matrix(col,row);
    
                            % Interpolation for u_z
                            Flux_global(top_combined_dofs(k+2), bottom_combined_dofs(m+2)) = Flux_global(top_combined_dofs(k+2), bottom_combined_dofs(m+2)) + interp_matrix(col,row);
                            Flux_global(bottom_combined_dofs(m+2), top_combined_dofs(k+2)) = Flux_global(bottom_combined_dofs(m+2), top_combined_dofs(k+2)) + interp_matrix(col,row);
                            end
    
                        end
                    end
                end
   %% 
            end
        end
    end

    % Apply diagonal stabilization
    for i = 1:size(Flux_global, 1)
        flux_sum = sum(Flux_global(i, :));
        Flux_global(i, i) = - flux_sum;
    end

    %disp('✅ Flux_global matrix completed.');
    %writematrix(Flux_global, 'Flux_global_3D.xlsx');
    %disp('Saved Flux_global matrix to Flux_global_3D.xlsx');

    %%%%%%%%%%% writematrix(Flux_global, '7Flux_global.xlsx');
    %%%%%%%%%%% disp('Saved Flux_global matrix to Flux_global.xlsx')


% ---- Apply K_ii Updates Only Once at the End ----

% % 🔹 Debugging: Check initial row sums
% row_sums_before = sum(Flux_global, 2);
% disp('Max absolute row sum before correction:');
% disp(max(abs(row_sums_before)));

%for i = 1:size(Flux_global, 1)
%    flux_sum = sum(Flux_global(i, :)) - Flux_global(i, i); % Sum all flux terms except K_ii itself
%    Flux_global(i, i) = Flux_global(i, i) - flux_sum; % Adjust existing value instead of overwriting
%end

% 🔹 Debugging: Check final row sums
% row_sums_after = sum(Flux_global, 2);
% disp('Max absolute row sum after correction:');
% disp(max(abs(row_sums_after)));

%%%%%%%%Relaxation%%%%%%%%%%%%%%%%%%%%%%
    % 🔹 **Zero out odd DOFs**
    % Flux_global(1:2:end, :) = 0;  
    % Flux_global(:, 1:2:end) = 0;  

    % 🔹 **Zero out even DOFs**
    %Flux_global(2:2:end, :) = 0;  
    %Flux_global(:, 2:2:end) = 0;  

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

   %%%%%%%%%%%% writematrix(Flux_global, '7Flux_global.xlsx');
    %disp('Saved Flux_global matrix to Flux_global.xlsx')
end
