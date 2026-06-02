function Visualize_Edges(x_min, x_max, y_min, y_max, z_min, z_max, ...
                         numElementsX, numElementsY, numElementsZ, ...
                         pValues, elements)
%% Signature
%  Function: Visualize_Edges
%  Purpose:  This function visualizes the wireframe of the mesh, showing
%            only the edges and nodes with full interactivity.
%  Input:    (Same as Visualize_Elements)
%  Output:   A Figure showing the wireframe of the Elements.
%% Function
if isempty(elements)
    return;
end

% --- 0. Initial Figure Setup ---
fig = figure('Name', 'Interactive Wireframe Visualization', 'NumberTitle', 'off');
ax = gca;
hold(ax, 'on');
axis(ax, 'equal');
grid(ax, 'on');
view(ax, 3);
title(ax, 'Edge & Node Visualization (Click for Info)');
xlabel(ax, 'X');
ylabel(ax, 'Y');
zlabel(ax, 'Z');
axis(ax, [x_min x_max y_min y_max z_min z_max]);

% --- 1. Get all unique nodes data ---
all_unique_nodes = getAllNodes(numElementsX,numElementsY,numElementsZ,elements);
node_coords = [];
nodes_flat = {};

if ~isempty(all_unique_nodes) && iscell(all_unique_nodes)
    nodes_flat = all_unique_nodes(:);
    non_empty_cells = ~cellfun('isempty', nodes_flat);
    nodes_flat = nodes_flat(non_empty_cells);
    
    if ~isempty(nodes_flat) && isstruct(nodes_flat{1})
        try
            node_coords = cell2mat(cellfun(@(n) [n.x, n.y, n.z], nodes_flat, 'UniformOutput', false));
        catch
            warning('Could not extract x, y, z coordinates from the "nodes" variable for plotting.');
        end
    end
end

% --- 2. Iterate through and plot each edge ---
for i = 1:numel(elements)
    current_element = elements(i);
    
    if ~isfield(current_element, 'nodes') || numel(current_element.nodes) ~= 8
        continue;
    end
    nodes_in_elem = current_element.nodes;
    element_vertices = [[nodes_in_elem.x]', [nodes_in_elem.y]', [nodes_in_elem.z]'];

    % Face plotting and color mapping logic has been removed.
    
    % Plot the Edges explicitly
    if isfield(current_element, 'edges')
        local_id_map = containers.Map('KeyType', 'char', 'ValueType', 'double');
        for k = 1:8
            key = mat2str([nodes_in_elem(k).IDx, nodes_in_elem(k).IDy, nodes_in_elem(k).IDz]);
            local_id_map(key) = k;
        end
        
        for j = 1:numel(current_element.edges)
            edge_node_IDs = current_element.edges(j).ID;

            if ismatrix(edge_node_IDs) && all(size(edge_node_IDs) == [2, 3])
                key1 = mat2str(edge_node_IDs(1,:));
                key2 = mat2str(edge_node_IDs(2,:));
                
                if isKey(local_id_map, key1) && isKey(local_id_map, key2)
                    idx1 = local_id_map(key1);
                    idx2 = local_id_map(key2);
                    
                    edge_coords = element_vertices([idx1, idx2], :);
                    
                    % Draw edges with new style: black and slightly thinner
                    h_edge = plot3(ax, edge_coords(:,1), edge_coords(:,2), edge_coords(:,3), ...
                                   'Color', 'k', 'LineWidth', 1.5);
                    
                    info_edge.type = 'Edge';
                    info_edge.data = current_element.edges(j);
                    info_edge.parentElementID = [current_element.IDx, current_element.IDy, current_element.IDz];
                    h_edge.UserData = info_edge;
                end
            end
        end
    end
end

% Plot Nodes with a style that fits the wireframe look
if ~isempty(node_coords)
    scatter3(ax, node_coords(:,1), node_coords(:,2), node_coords(:,3), ...
             50, 'k', 'filled');
end

% --- 3. Create UI and Callbacks ---
info_textbox = annotation(fig, 'textbox', [0.02, 0.78, 0.22, 0.2], ...
    'String', 'Click for Info', ...
    'BackgroundColor', [1, 1, 0.9], 'VerticalAlignment', 'top', ...
    'HorizontalAlignment', 'left', 'FitBoxToText', 'off', ...
    'EdgeColor', 'black', 'Visible', 'on');

fig_data.nodes_coords = node_coords;
fig_data.nodes_structs = nodes_flat;
fig_data.info_textbox = info_textbox;
fig.UserData = fig_data;

% Set both motion and click callbacks to the same update function
set(fig, 'WindowButtonMotionFcn', @updateInfoWindow_Edges);
set(fig, 'WindowButtonDownFcn', @updateInfoWindow_Edges);

hold(ax, 'off');
rotate3d(fig, 'on');

end

% --- Callback Function (Simplified for Edges and Nodes) ---
function updateInfoWindow_Edges(fig, ~)
    ax = findobj(fig, 'Type', 'axes');
    fig_data = fig.UserData;
    info_textbox = fig_data.info_textbox;
    
    info_string = ''; 

    % Step 1: Always check for the closest node first (Node Priority)
    if ~isempty(fig_data.nodes_coords)
        C = get(ax, 'CurrentPoint');
        cursor_pos = C(1,:);
        [dist, idx] = min(sum((fig_data.nodes_coords - cursor_pos).^2, 2));
        
        threshold = (diff(get(ax, 'XLim')) / 150)^2; 
        
        if dist < threshold
            node_data = fig_data.nodes_structs{idx};
            info_string = sprintf('Type: Node\nIDx: %d, IDy: %d, IDz: %d\nPos: (%.2f, %.2f, %.2f)\nDOFs: [%s]',...
                node_data.IDx, node_data.IDy, node_data.IDz, ...
                node_data.x, node_data.y, node_data.z, ...
                num2str(node_data.dofs));
        end
    end
    
    % Step 2: If no node was selected, check for edges
    if isempty(info_string)
        current_object = get(fig, 'CurrentObject');
        if ~isempty(current_object) && isprop(current_object, 'UserData') && ~isempty(current_object.UserData)
            userData = current_object.UserData;
            if isstruct(userData) && isfield(userData, 'type')
                % The only other interactive object is the Edge
                if strcmp(userData.type, 'Edge')
                    edge_data = userData.data;
                    parent_id = userData.parentElementID;
                    id_content_str = mat2str(edge_data.ID, 3);
                    info_string = sprintf('Type: Edge\nParent Element ID: [%d,%d,%d]\nEdge Local Node IDs:\n%s\nDOFs: [%s]',...
                        parent_id(1), parent_id(2), parent_id(3), ...
                        id_content_str, ...
                        num2str(edge_data.dofs));
                end
            end
        end
    end

    % Step 3: Update the text box
    if isempty(info_string)
        set(info_textbox, 'String', 'Click for Info');
    else
        set(info_textbox, 'String', info_string);
    end
end