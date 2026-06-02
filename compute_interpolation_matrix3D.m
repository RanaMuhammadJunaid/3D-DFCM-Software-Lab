function interp_matrix = compute_interpolation_matrix3D(p1, p2)
interp_matrix = zeros((p2 + 1)^2, (p1 + 1)^2);
%4 vertex
for i=1:4
    interp_matrix(i, i) = 1;
end
num_single_edge_modes_min = min((p1-1),(p2-1));
num_face_modes_min = min((p1 - 1)^2, (p2 - 1)^2);

    %4 edges, used modes - unused modes - used modes - unused modes - used modes - unused modes -used modes - unused modes
    for i=5:4+num_single_edge_modes_min
        interp_matrix(i, i) = 1;
        %disp(i);disp(i);
    end

    for i=5+(p2-1):4+(p2-1)+num_single_edge_modes_min
        j=i+p1-p2;
        interp_matrix(i, j) = 1;
        %disp(i);disp(j);
    end
    
    for i=5+2*(p2-1):4+2*(p2-1)+num_single_edge_modes_min
        j=i+2*(p1-p2);
        interp_matrix(i, j) = 1;
        %disp(i);disp(j);
    end
    for i=5+3*(p2-1):4+3*(p2-1)+num_single_edge_modes_min
        j=i+3*(p1-p2);
        interp_matrix(i, j) = 1;
        %disp(i);disp(j);
    end    
    
    %1 face
    for i = 5+4*(p2-1):4+4*(p2-1)+num_face_modes_min
        j=i+4*(p1-p2);
        interp_matrix(i, j) = 1;
        %disp(i);disp(j);
    end
end
%sequence of combined DoF is:
% right_combined_dofs = [El1.nodes(2).dofs, El1.nodes(3).dofs, El1.nodes(7).dofs, El1.nodes(6).dofs, ...
%                         El1_edge2_dofs, El1_edge7_dofs, El1_edge10_dofs, El1_edge6_dofs, right_face_dofs];
