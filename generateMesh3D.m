% Created: April 23, 2025 | Atalay Ceber
% Updated: October 2, 2025 | Atalay Ceber

function [elements] = generateMesh3D(x_min, x_max, y_min, y_max, z_min, z_max, numElementsX, numElementsY, numElementsZ, pMatrix, YoungsModulus, PoissonsRatio)
    
    fprintf("\nStarting the mesh generator ...");

    % Calculate element size in each direction
    dx = (x_max - x_min) / numElementsX;
    dy = (y_max - y_min) / numElementsY;
    dz = (z_max - z_min) / numElementsZ;

    nodeID = [];
    nodeList = [];

    % Generate node coordinates and IDs
    for k = 0:numElementsZ
        for j = 0:numElementsY
            for i = 0:numElementsX

                x = x_min + i * dx;
                y = y_min + j * dy;
                z = z_min + k * dz;

                nodeID = [i+1, j+1, k+1]; % Updated @ 2 October
                nodeList = [nodeList; nodeID, x, y, z];
            end
        end
    end

    elementID = [];
    elementList = [];

    % Total number of nodes in one XY layer
    NodesPerLayer = (numElementsX + 1) * (numElementsY + 1);

    % Generate element connectivity (hexahedral elements)
    for k = 1:numElementsZ
        for j = 1:numElementsY
            for i = 1:numElementsX

                % Compute node indices for the 8 corner nodes of the element
                n1 = i + (j - 1) * (numElementsX + 1) + (k - 1) * NodesPerLayer;
                n2 = n1 + 1;
                n3 = n2 + (numElementsX + 1);
                n4 = n3 - 1;
                n5 = n1 + (numElementsX + 1) * (numElementsY + 1);
                n6 = n5 + 1;
                n7 = n6 + (numElementsX + 1);
                n8 = n7 - 1;

                p = pMatrix(i, j, k);  % Polynomial degree of the element

                elementID = [i, j, k];
                elementList = [elementList; elementID, n1, n2, n3, n4, n5, n6, n7, n8, p];
            end
        end
    end

    nodes = [];

    % Convert node list into a structured array
    for n = 1:size(nodeList, 1)
        node.IDx = nodeList(n, 1);
        node.IDy = nodeList(n, 2);
        node.IDz = nodeList(n, 3);
        node.ID = [nodeList(n, 1), nodeList(n, 2), nodeList(n, 3)];
        node.x = nodeList(n, 4);
        node.y = nodeList(n, 5);
        node.z = nodeList(n, 6);

        nodes = [nodes; node];
    end   

    elements = [];
    dof_counter = 1;  % Start DOF counter from 1

    % Generate structured element data
    for e = 1:size(elementList, 1)
        element = struct();
        
        % Store element location in grid
        element.IDx = [elementList(e, 1)];
        element.IDy = [elementList(e, 2)];
        element.IDz = [elementList(e, 3)];
        
        nodeIDs = elementList(e, 4:11);
        element.nodes = struct([]);
    
        % Assign node data to the element
        for i = 1:length(nodeIDs)
            nID = nodeIDs(i);
            element.nodes(i).IDx = nodes(nID).IDx;
            element.nodes(i).IDy = nodes(nID).IDy;
            element.nodes(i).IDz = nodes(nID).IDz;
            element.nodes(i).x = nodes(nID).x;
            element.nodes(i).y = nodes(nID).y;
            element.nodes(i).z = nodes(nID).z;
        end
    
        element.internal.dofs = [];  % Initialize internal DOFs
    
        % Define edges using local node indices (12 edges for a hexahedron)
        edgeLocal = [
            1 2; 2 3; 4 3; 1 4;
            1 5; 2 6; 3 7; 4 8;
            5 6; 6 7; 8 7; 5 8
        ];
        element.edges = struct([]);
        for i = 1:size(edgeLocal, 1)
            localIdx = edgeLocal(i, :);      
            globalIDs = nodeIDs(localIdx); 
      
            element.edges(i).ID = [nodes(globalIDs(1)).ID;
                                   nodes(globalIDs(2)).ID];  % Store edge nodes
            element.edges(i).dofs = [];  % Initialize edge DOFs
        end
    
        % Define faces using local node indices (6 quadrilateral faces)
        faceLocal = [
            1 2 3 4;
            1 2 6 5;
            2 3 7 6;
            3 4 8 7;
            4 1 5 8;
            5 6 7 8
        ];
        element.faces = struct([]);
        for i = 1:size(faceLocal, 1)
            localIdx = faceLocal(i, :); 
            globalIDs = nodeIDs(localIdx);  
            coords = zeros(4, 3);
            for j = 1:4
                n = globalIDs(j);
                coords(j, :) = [nodes(n).x, nodes(n).y, nodes(n).z];
            end
            element.faces(i).ID = [nodes(globalIDs(1)).ID;
                                   nodes(globalIDs(2)).ID;
                                   nodes(globalIDs(3)).ID;
                                   nodes(globalIDs(4)).ID];
            element.faces(i).dofs = [];  % Initialize face DOFs
        end
    
        % Assign material properties
        element.p = elementList(e, end);
        element.E = YoungsModulus(e);
        element.nu = PoissonsRatio(e);

        % Assign DOFs to corner nodes
        for n = 1:8
            element.nodes(n).dofs = [dof_counter, dof_counter + 1, dof_counter + 2];
            dof_counter = dof_counter + 3;
        end
        
        % If p > 1, assign edge, face, and internal DOFs
        if element.p ~= 1
            for n = 1:12
                for p_idx = 1:element.p - 1
                    element.edges(n).dofs = [element.edges(n).dofs, dof_counter, dof_counter + 1, dof_counter + 2];
                    dof_counter = dof_counter + 3;
                end
            end

            for n = 1:6
                for p_idx = 1:(element.p - 1)^2
                    element.faces(n).dofs = [element.faces(n).dofs, dof_counter, dof_counter + 1, dof_counter + 2];
                    dof_counter = dof_counter + 3;
                end
            end

            for p_idx = 1:(element.p - 1)^3
                element.internal.dofs = [element.internal.dofs, dof_counter, dof_counter + 1, dof_counter + 2];
                dof_counter = dof_counter + 3;
            end
        end

        elements = [elements; element];  % Append to final element list
    end

    fprintf("\nFinished the mesh generator.\n")
end 