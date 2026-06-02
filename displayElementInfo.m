% --- Helper function to display information in a formatted way ---
function displayElementInfo(el)
%% Signature
% Input: element(struct)
% Output: information about the element
%% Function

fprintf('\n--- Element Information [IDx:%d, IDy:%d, IDz:%d] ---\n', el.IDx, el.IDy, el.IDz);
fprintf('Scalar Properties:\n');
fprintf('  p-Value : %d\n', el.p);
fprintf('  E       : %.2e\n', el.E);
fprintf('  nu      : %.4f\n', el.nu);
fprintf('-----------------------------------------------------\n');
% Display Internal Info
if isfield(el, 'internal') && ~isempty(el.internal) && isfield(el.internal, 'dofs') && ~isempty(el.internal.dofs)
    dofs_array = el.internal.dofs;
    % Check if dofs_array is not empty before calling min/max
    if ~isempty(dofs_array)
        fprintf('  Internal: %d dofs [%d~%d]\n', numel(dofs_array), min(dofs_array), max(dofs_array));
    end
end
fprintf('-----------------------------------------------------\n');
% Display Nodes Info
if isfield(el, 'nodes') && ~isempty(el.nodes)
    fprintf('Nodes (%d total):\n', numel(el.nodes));
    fprintf('  Local # |  ID(x,y,z)  | Global Coords (x,y,z) | DOFs\n');
    fprintf('  --------|-------------|-----------------------|----------------\n');
    for i = 1:numel(el.nodes)
        n = el.nodes(i);
        fprintf('  %-7d | [%d, %d, %d]   | (%-5.2f, %-5.2f, %-5.2f) | %s\n', ...
            i, n.IDx, n.IDy, n.IDz, n.x, n.y, n.z, mat2str(n.dofs));
    end
    fprintf('-----------------------------------------------------\n');
end

% Display Edges Info
if isfield(el, 'edges') && ~isempty(el.edges)
    fprintf('Edges (%d total):\n', numel(el.edges));
    for i = 1:numel(el.edges)
        e = el.edges(i);
        idStr = mat2str(e.ID, 3);
        fprintf('  Edge %-2d | ID Content: %-22s | DOFs: %s\n', i, idStr, mat2str(e.dofs));
    end
    fprintf('-----------------------------------------------------\n');
end

% Display Faces Info
if isfield(el, 'faces') && ~isempty(el.faces)
    fprintf('Faces (%d total):\n', numel(el.faces));
    for i = 1:numel(el.faces)
        f = el.faces(i);
        fprintf('  --- Face %-2d ---\n', i);

        % Display the 4 local node IDs that form the face
        if isfield(f, 'ID') && ismatrix(f.ID) && all(size(f.ID) == [4, 3])
            fprintf('  Local Node IDs:\n');
            fprintf('    Node 1: [%d, %d, %d]\n', f.ID(1,1), f.ID(1,2), f.ID(1,3));
            fprintf('    Node 2: [%d, %d, %d]\n', f.ID(2,1), f.ID(2,2), f.ID(2,3));
            fprintf('    Node 3: [%d, %d, %d]\n', f.ID(3,1), f.ID(3,2), f.ID(3,3));
            fprintf('    Node 4: [%d, %d, %d]\n', f.ID(4,1), f.ID(4,2), f.ID(4,3));
        else
            fprintf('  Local Node IDs: (Data not available or invalid format)\n');
        end

        % Display the DOFs for the face
        if isfield(f, 'dofs')
            fprintf('  DOFs    : %s\n', mat2str(f.dofs));
        end
    end
    fprintf('-----------------------------------------------------\n\n');
end
end