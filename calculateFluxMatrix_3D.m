function FluxMatrix = calculateFluxMatrix_3D(numElementsX,numElementsY,numElementsZ,pValues,Elements)
%% Signature
%{
input: 
        numElementsX,numElementsY,numElementsZ: number of elements in xyz direction
        pValues: p matrix
        Elements: initial mesh with elements, 8*1

called functions: 
        reshapeElements(Elements)： elements(numOfElements) -->> elements_reshaped(numElementsX,numElementsY,numElementsZ)
        populate_flux_matrix_3D():  get flux matrix.

output:
        FluxMatrix: nDOF*nDOF matrix
%}
%% Function
     fprintf("\nComputing the flux matrix ...");

    elements_reshaped = reshapeElements(Elements);
    first_element_dof_map = zeros(numElementsX,numElementsY,numElementsZ);
    for h=1:numElementsZ
        for s = 1:numElementsY
            for r = 1:numElementsX
                first_element_dof_map(r,s,h) = elements_reshaped(r,s,h).nodes(1).dofs(1);
            end
        end
    end
    FluxMatrix = populate_flux_matrix_3D(numElementsX,numElementsY,numElementsZ,pValues,first_element_dof_map,elements_reshaped);

     fprintf("\nFinished computation of the flux matrix.\n");
end

