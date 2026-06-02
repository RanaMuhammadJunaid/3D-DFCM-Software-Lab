function [pValues, EValues, nuValues,elements,K_final_3D,K_flux_3D,K_BCs_3D,F_3D,U_3D] ...
    = queryElements(x_min, x_max, y_min, y_max, z_min, z_max, ...
    numElementsX, numElementsY, numElementsZ, ...
    pValues, EValues, nuValues,elements, voidFunction,void_id, max_depth, visualize, ...
    DirichletBCs,NeumannBCs)
%% Signature
%{
input:
        elements: The complete mesh data, stored as a struct array. Each
                  entry contains information about one element, including its
                  nodes, edges, faces, and material properties.

called functions:
        input():            Gets command-line input from the user.
        strsplit():         Parses the user's command string.
        str2double():       Converts string arguments (IDs) to numbers.
        fprintf():          Prints formatted information to the Command Window.
        displayElementInfo(el): A nested helper function to display the
                                detailed information of a single element.
        setElement(el):     A placeholder function to be called to set or
                            modify an element's properties.

output:
        pValues: Changed pValues.
        EValues: Changed EValues.
        nuValues: Changed nuValues.
        elements: Regenerated Mesh.
        K_Flux_3D: Flux matrix in 3D case.
        K_BCs_3D,F_3D: BCs.
        K_final_3D: Assembled stiffness matrix in 3D case.
        U_3D: Solved displacements.
How to call this function:
    example:
queryElements(x_min, x_max, y_min, y_max, z_min, z_max, ...
            numElementsX, numElementsY, numElementsZ, ...
            pValues, EValues, nuValues, ...
            @(x,y,z) isInVoid3D(x,y,z,void_id),void_id,max_depth,false,DirichletBCs,NeumannBCs);
Actually, this function is not so useful, write it is just for fun.
%}
%% Function
% uncomment this part if you need.

% Generate mesh
[elements] = generateMesh3D(x_min, x_max, y_min, y_max, z_min, z_max, ...
    numElementsX, numElementsY, numElementsZ, ...
    pValues, EValues, nuValues);
%{
% Compute Block Diagonal Global Stiffness Matrix
K_stiffness_3D = assembleFCMStiffness3D(elements, ...
                    @(x,y,z) isInVoid3D(x,y,z,void_id), max_depth, visualize);
K_flux_3D = calculateFluxMatrix_3D(numElementsX,numElementsY,numElementsZ,pValues,elements);
%}

% --- Welcome Message & Initial Setup ---
if nargin < 1 || isempty(elements) || ~isstruct(elements)
    error('Input must be a valid, non-empty "elements" struct array.');
end

fprintf('Welcome to the Element Query Interface.\n');
fprintf('Type "help" for a list of commands or "exit" to quit.\n');
fprintf('-----------------------------------------------------\n');

% --- Main Command Loop ---
while true
    % Get user input as a string
    commandStr = input('Query > ', 's');

    % If input is empty, continue to next loop iteration
    if isempty(commandStr)
        continue;
    end

    % Split the command string into parts (e.g., {'element', '1', '1', '1'})
    parts = strsplit(lower(commandStr));
    command = parts{1};
    args = parts(2:end);

    try
        % --- Command Parser ---
        switch command
            case {'exit', 'quit'}
                fprintf('Exiting query interface.\n');
                break; % Exit the while loop

            case 'help'
                fprintf('\nAvailable Commands:\n');
                fprintf('  element <IDx> <IDy> <IDz>        - Displays detailed info for the specified element.\n');
                fprintf('  element <IDx> <IDy> <IDz> set    - Calls the setElement function for the specified element.\n');
                fprintf('  generate                         - Generates the mesh with current parameter values.\n');
                %fprintf('  applybcs                         - Apply Boundary Conditions to the Model.\n');
                %fprintf('  solve                            - Solve the system.\n');
                fprintf('  help                           - Shows this help message.\n');
                fprintf('  exit / quit                    - Exits the function.\n\n');

            case 'generate'
                % Generate mesh
                [elements] = generateMesh3D(x_min, x_max, y_min, y_max, z_min, z_max, ...
                    numElementsX, numElementsY, numElementsZ, ...
                    pValues, EValues, nuValues);

                % If you wanna save the matrices,uncomment the following codes pls.

                %assembly and saving


                K_BCs_3D = assembleFCMStiffness3D(elements, ...
                    @(x,y,z) isInVoid3D(x,y,z,void_id), max_depth, false);
                K_flux_3D = calculateFluxMatrix_3D(numElementsX,numElementsY,numElementsZ,pValues,elements);
                %{
                P_flux = 1e8; % penalty factor for fluxes
                K_final_3D = K_stiffness_3D + P_flux * K_flux_3D + K_BCs_3D;

                % Save K_global_3D to an Excel file
                K_filename = 'K_global_3D.xlsx';
                writematrix(K_global_3D, K_filename);
                disp(['✅ Global stiffness matrix saved to ', K_filename]);

                % Save Flux_global_3D to an Excel file
                Flux_filename = 'Flux_global_3D.xlsx';
                writematrix(Flux_global_3D, Flux_filename);
                disp(['✅ Flux matrix saved to ', Flux_filename]);

                % Save Global_Matrix_3D to an Excel File
                Global_Matrix_filename = 'Global_Matrix_3D.xlsx';
                writematrix(Global_Matrix_3D, Global_Matrix_filename);
                disp(['✅ Global matrix saved to ', Global_Matrix_filename]);
                %}

                %Visualize_Nodes(numElementsX,numElementsY,numElementsZ,elements);
                %Visualize_Edges(x_min, x_max, y_min, y_max, z_min, z_max, numElementsX, numElementsY, numElementsZ, pValues,elements);
                %Visualize_Elements(x_min, x_max, y_min, y_max, z_min, z_max, numElementsX, numElementsY, numElementsZ, pValues,elements);
%{
            case 'applybcs'
                % Apply Dirichlet Boundary Conditions
                P_BCs = 1e8; % penalty factor for BCs
                K_BCs_3D = applyDirichletBCs3D(DirichletBCs, elements, P_BCs);
                % Apply Neumann Boundary Conditions
                F_3D = applyNeumannBCs3D(NeumannBCs, numElementsX,numElementsY, numElementsZ, pValues, elements);
            case 'solve'
                % System Assembly
                P_flux = 1e8; % penalty factor for fluxes
                K_final_3D = K_stiffness_3D + P_flux * K_flux_3D + K_BCs_3D;
                % Solve System
                U_3D = K_final_3D \ F_3D;
%}
            case 'element'
                % --- Element Query & Set Logic ---
                if numel(args) < 3
                    fprintf('Error: "element" command requires at least 3 arguments. Usage: element <IDx> <IDy> <IDz> [set]\n');
                    continue;
                end
                id_args = args(1:3);
                IDs = cellfun(@str2double, id_args);
                if any(isnan(IDs))
                    fprintf('Error: The first 3 arguments (IDs) must be numeric.\n');
                    continue;
                end

                targetIDx = IDs(1);
                targetIDy = IDs(2);
                targetIDz = IDs(3);

                % Find the matching element and its index in the array
                foundElement = [];
                elementIndex = -1; % We need the index to update the array
                for i = 1:numel(elements)
                    if elements(i).IDx == targetIDx && ...
                            elements(i).IDy == targetIDy && ...
                            elements(i).IDz == targetIDz
                        foundElement = elements(i);
                        elementIndex = i; % Store the index
                        break;
                    end
                end

                if isempty(foundElement)
                    fprintf('Element with ID [%d, %d, %d] not found.\n', targetIDx, targetIDy, targetIDz);
                    continue;
                end

                % --- Sub-command handling ---
                if numel(args) == 3
                    displayElementInfo(foundElement);
                elseif numel(args) == 4
                    sub_command = args{4};
                    if strcmp(sub_command, 'set')
                        % Call setElement and CAPTURE the returned, modified element
                        [pValues, EValues, nuValues,modifiedElement] = setElement(pValues, EValues, nuValues,foundElement);

                        % UPDATE the main elements array with the modified one
                        elements(elementIndex) = modifiedElement;
                        fprintf('Element [%d, %d, %d] has been updated in the session.\n', targetIDx, targetIDy, targetIDz);
                    else
                        fprintf('Error: Unknown sub-command "%s" for element.\n', sub_command);
                    end
                else
                    fprintf('Error: Too many arguments for "element" command.\n');
                end
            otherwise
                fprintf('Error: Unknown command "%s". Type "help" for available commands.\n', command);
        end
    catch ME
        fprintf('An error occurred: %s\n', ME.message);
    end
end
end