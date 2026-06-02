%==========================================================================
% Author(s): Florian Seilersdorfer, Abdullah Shakeel
%==========================================================================

function subcells = subdivideCell3D(parent_cell)

    % Input:
    % parent_cell ... matrix containing the corner node coordinates of the
    %                parent cell
    %                [x1, y1, z1; ...
    %                  ⋮   ⋮
    %                 x8, y8, z8]
    %
    % Output:
    % subcells ... cell array containing the subcells after subdivision
    %               {subcell1; subcell2; ...; subcell8}
    %               subcelli is of the same structure as parent_cell, i. e.
    %               a 8x3 matrix

    % compute edge midpoints
    % inititialize with zeros
    edge_midpoints = zeros(12, 3);
    % bottom edges (consistent numbering)
    edge_midpoints(1:4, :) = ( parent_cell([1,2,3,4], :) + parent_cell([2,3,4,1], :) ) / 2;
    % vertical edges (consistent numbering)
    edge_midpoints(5:8, :) = ( parent_cell([1,2,3,4], :) + parent_cell([5,6,7,8], :) ) / 2;
    % top edges (consistent numbering)
    edge_midpoints(9:12, :) = ( parent_cell([5,6,7,8], :) + parent_cell([6,7,8,5], :) ) / 2;

    % compute face midpoints
    % initialize with zeros
    face_midpoints = zeros(6, 3);
    % bottom face (consistent numbering)
    face_midpoints(1, :) = mean(parent_cell([1,2,3,4], :)); 
    % side faces (consistent numbering)
    face_midpoints(2, :) = mean(parent_cell([1,2,5,6], :));
    face_midpoints(3, :) = mean(parent_cell([2,3,6,7], :));
    face_midpoints(4, :) = mean(parent_cell([3,4,7,8], :));
    face_midpoints(5, :) = mean(parent_cell([1,4,5,8], :));
    % top face (consistent numbering)
    face_midpoints(6, :) = mean(parent_cell([5,6,7,8], :));

    % compute centroid of the parent cell
    centroid = mean(parent_cell);

    % construct subcells (numbering of subcells according to node numbering
    % convention!)
    subcells = {
        % subcell 1
        [parent_cell(1, :); edge_midpoints(1, :); face_midpoints(1, :); edge_midpoints(4,:); ...
         edge_midpoints(5, :); face_midpoints(2, :); centroid; face_midpoints(5, :)]; 
        % subcell 2
        [edge_midpoints(1, :); parent_cell(2, :); edge_midpoints(2, :); face_midpoints(1, :); ...
         face_midpoints(2, :); edge_midpoints(6, :); face_midpoints(3, :); centroid];
         % subcell 3
         [face_midpoints(1, :); edge_midpoints(2, :); parent_cell(3, :); edge_midpoints(3, :); ...
          centroid; face_midpoints(3, :); edge_midpoints(7, :); face_midpoints(4, :)];
         % subcell 4
         [edge_midpoints(4, :); face_midpoints(1, :); edge_midpoints(3, :); parent_cell(4, :); ...
          face_midpoints(5, :); centroid; face_midpoints(4, :); edge_midpoints(8, :)];
         % subcell 5
         [edge_midpoints(5, :); face_midpoints(2, :); centroid; face_midpoints(5, :); ...
          parent_cell(5, :); edge_midpoints(9, :); face_midpoints(6, :); edge_midpoints(12, :)];
         % subcell 6
         [face_midpoints(2, :); edge_midpoints(6, :); face_midpoints(3, :); centroid; ...
          edge_midpoints(9, :); parent_cell(6, :); edge_midpoints(10, :); face_midpoints(6, :);];
         % subcell 7
         [centroid; face_midpoints(3, :); edge_midpoints(7, :); face_midpoints(4, :); ...
          face_midpoints(6, :); edge_midpoints(10, :); parent_cell(7, :); edge_midpoints(11, :);];
         % subcell 8
         [face_midpoints(5, :); centroid; face_midpoints(4, :); edge_midpoints(8, :); ...
          edge_midpoints(12, :); face_midpoints(6, :); edge_midpoints(11, :); parent_cell(8, :)];
    };
end