function FluxMatrix = arda_GetFlux(elements)

    fprintf("\nComputing the flux matrix ...");

    try
        tot_Dof = elements(end).internal.dofs(end);
    catch
        tot_Dof = elements(end).nodes(end).dofs(end);
    end
    
    num_elements = numel(elements);
    index_accumulator = cell(num_elements, 1);
    
    % parfor i = 1:num_elements
    for i = 1:num_elements

        el = elements(i);
        indexMap = getNearby(el, elements);
        index_accumulator{i} = indexMap;
    end
    all_indices = vertcat(index_accumulator{:});
    
    if isempty(all_indices)
        FluxMatrix = sparse(tot_Dof, tot_Dof);
        return;
    end
    
    I = all_indices(:, 1);
    J = all_indices(:, 2);
    V = ones(size(I));
    
    S_off_diagonal = sparse(I, J, V, tot_Dof, tot_Dof); 
    
    row_sums = sum(S_off_diagonal, 2);
    
    diag_matrix = spdiags(-row_sums, 0, tot_Dof, tot_Dof);
    
    FluxMatrix = S_off_diagonal + diag_matrix;

    fprintf("\nFinished computation of the flux matrix.\n")
    
end
