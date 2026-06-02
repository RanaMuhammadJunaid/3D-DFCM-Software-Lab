function nodes_array = getAllNodes(numElementsX,numElementsY,numElementsZ,elements)
%% Signature
% Function： getAllNodes
% Input:    [elements]
%           numElementsX,numElementsY,numElementsZ
% Output:   [Nodes_array]
%% 
% combine every nodes from different elements in one array
array_dims = [numElementsX + 1, numElementsY + 1, numElementsZ + 1];
nodes_array = repmat(elements(1).nodes(1), array_dims);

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

end