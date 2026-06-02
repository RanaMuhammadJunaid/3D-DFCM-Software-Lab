function elements_out = reshapeElements(elements_in)
%% Signature
%{
input: 
        elements_in: initial mesh with elements, 8*1 struct
output:
        elements_out: elements(numElementsX,numElementsY,numElementsZ)
%}
%% Function

    % Reshapes a 1D struct array into a 3D array based on IDx, IDy, and IDz fields.
    % Each element from elements_in is placed at the position (IDx, IDy, IDz)
    % in the output array elements_out.

    if isempty(elements_in)
        elements_out = [];
        return;
    end

    % Determine the dimensions of the output array from max ID values.
    maxIDx = max([elements_in.IDx]);
    maxIDy = max([elements_in.IDy]);
    maxIDz = max([elements_in.IDz]);

    % Pre-allocate the output struct array for performance.
    fnames = fieldnames(elements_in(1));
    empty_vals = repmat({[]}, numel(fnames), 1);
    empty_struct = cell2struct(empty_vals, fnames, 1);
    elements_out = repmat(empty_struct, maxIDx, maxIDy, maxIDz);

    % Populate the new array by placing each element at its ID-specified coordinates.
    for i = 1:numel(elements_in)
        elem = elements_in(i);
        elements_out(elem.IDx, elem.IDy, elem.IDz) = elem;
    end
end