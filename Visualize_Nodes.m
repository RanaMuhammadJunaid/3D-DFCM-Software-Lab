function nodes_array = Visualize_Nodes(numElementsX,numElementsY,numElementsZ,elements)
%% Signature
% Function： Visualize Nodes
% Input:    [elements]
%           numElementsX,numElementsY,numElementsZ
% Output:   [Nodes_array]
%           Figure
%% 
% combine every nodes from different elements in one array
array_dims = [numElementsX + 1, numElementsY + 1, numElementsZ + 1];
nodes_array = getAllNodes(numElementsX,numElementsY,numElementsZ,elements);

% Populate the nodes_array with node coordinates from elements
for i = 1:numel(elements)
    nodes_in_current_element = elements(i).nodes;
    
    for j = 1:numel(nodes_in_current_element)
        current_node = nodes_in_current_element(j);
        
        idx = current_node.IDx;
        idy = current_node.IDy;
        idz = current_node.IDz;
        
        nodes_array(idx+1, idy+1, idz+1) = current_node;
    end
end


figure;
coords = [[nodes_array.x]' [nodes_array.y]' [nodes_array.z]'];
scatter3(coords(:,1), coords(:,2), coords(:,3), 'filled');
title('Node positions'); axis equal;
end