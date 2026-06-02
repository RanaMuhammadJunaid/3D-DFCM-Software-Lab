function Visualize_Elements(x_min, x_max, y_min, y_max, z_min, z_max, ...
                            numElementsX, numElementsY, numElementsZ, ...
                            pValues,elements)
%% Signature
%  Function: Visualize_Elements
%  Input:    xyz domain
%            pValues
%            elements(the whole mesh)
%            numElementsX,numElementsY,numElementsZ,elements
%            
%  Output:   An interactive Figure of Elements, Nodes, and Edges.
%% Function
if isempty(elements)
    return;
end

% --- 0. Initial Figure Setup ---
fig = figure('Name', 'Interactive FEM Mesh Visualization', 'NumberTitle', 'off');
ax = gca;
hold(ax, 'on');
axis(ax, 'equal');
grid(ax, 'on');
view(ax, 3);
title(ax, 'Element Visualization (Click for Info)');
xlabel(ax, 'X');
ylabel(ax, 'Y');
zlabel(ax, 'Z');
axis(ax, [x_min x_max y_min y_max z_min z_max]);

% --- 1. Establish the mapping from p-values to colors ---
p_map = containers.Map();
if ~isempty(pValues)
    unique_p = unique(pValues);
    if ~isempty(unique_p)
        num_unique_p = numel(unique_p);
        cmap = jet(num_unique_p);
        values_cell = mat2cell(cmap, ones(1, num_unique_p), 3);
        p_map = containers.Map(unique_p, values_cell);
    end
end

% --- 2. Get all unique nodes data ---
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

% --- 3. Define Element Topology ---
faces_definition = [1 2 3 4; 1 4 8 5; 2 3 7 6; 3 4 8 7; 1 2 6 5; 5 6 7 8];

% --- 4. Iterate through and plot each element and edge ---
for i = 1:numel(elements)
    current_element = elements(i);
    
    if ~isfield(current_element, 'nodes') || numel(current_element.nodes) ~= 8
        continue;
    end
    nodes_in_elem = current_element.nodes;
    element_vertices = [[nodes_in_elem.x]', [nodes_in_elem.y]', [nodes_in_elem.z]'];

    % Get the color for the current element with robust type checking
    if isKey(p_map, current_element.p)
        retrieved_value = p_map(current_element.p);
        % Robustness fix: check if the returned value is a cell and unpack it if so.
        if iscell(retrieved_value)
            element_color = retrieved_value{1};
        else
            element_color = retrieved_value;
        end
    else
        element_color = [0.8, 0.8, 0.8];
    end
    
    h_patch = patch(ax, 'Vertices', element_vertices, ...
                      'Faces', faces_definition, ...
                      'FaceColor', element_color, ...
                      'EdgeColor', 'none', ...
                      'FaceAlpha', 0.6);
    
    info_el.type = 'Element';
    info_el.data = current_element;
    h_patch.UserData = info_el;
    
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
                    
                    h_edge = plot3(ax, edge_coords(:,1), edge_coords(:,2), edge_coords(:,3), ...
                                   'Color', [0.2 0.2 0.2], 'LineWidth', 2);
                    
                    info_edge.type = 'Edge';
                    info_edge.data = current_element.edges(j);
                    info_edge.parentElementID = [current_element.IDx, current_element.IDy, current_element.IDz];
                    h_edge.UserData = info_edge;
                end
            end
        end
    end
end

if ~isempty(node_coords)
    scatter3(ax, node_coords(:,1), node_coords(:,2), node_coords(:,3), ...
             150, 'k', 'filled', 'MarkerEdgeColor', 'y', 'LineWidth', 1.5);
end

% --- 5. Create UI and Callbacks ---
info_textbox = annotation(fig, 'textbox', [0.02, 0.78, 0.22, 0.2], ...
    'String', 'Click for Info', ...
    'BackgroundColor', [1, 1, 0.9], 'VerticalAlignment', 'top', ...
    'HorizontalAlignment', 'left', 'FitBoxToText', 'off', ...
    'EdgeColor', 'black', 'Visible', 'on');

fig_data.nodes_coords = node_coords;
fig_data.nodes_structs = nodes_flat;
fig_data.info_textbox = info_textbox;
fig.UserData = fig_data;

set(fig, 'WindowButtonMotionFcn', @updateInfoWindow);
set(fig, 'WindowButtonDownFcn', @updateInfoWindow);

hold(ax, 'off');
camlight(ax, 'headlight');
lighting(ax, 'gouraud');
rotate3d(fig, 'on');

end

% --- Callback Function ---
function updateInfoWindow(fig, ~)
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
    
    % Step 2: If no node was selected, check for elements or edges
    if isempty(info_string)
        current_object = get(fig, 'CurrentObject');
        if ~isempty(current_object) && isprop(current_object, 'UserData') && ~isempty(current_object.UserData)
            userData = current_object.UserData;
            if isstruct(userData) && isfield(userData, 'type')
                switch userData.type
                    case 'Element'
                        el = userData.data;
                        info_string = sprintf('Type: Element\nID: [%d, %d, %d]\np-Value: %d\nE: %.2e\nnu: %.2f', ...
                            el.IDx, el.IDy, el.IDz, el.p, el.E, el.nu);
                    case 'Edge'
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