%==========================================================================
% Author(s): Florian Seilersdorfer
%==========================================================================

% Remove variables, close figures, clear command console
clear;
close all; 
clc;


addpath("helpers/");
% p = gcp('nocreate');
% if isempty(p)
%     disp('Starting parallel pool...');
%     parpool; 
% end


% Delete Excel files from previous computations
if isfile("K_stiffness_3D.xlsx") % check if file exists
    delete("K_stiffness_3D.xlsx");
end
if isfile("K_flux_3D.xlsx") % check if file exists
    delete("K_flux_3D.xlsx");
end

% === Step 1: Define Input
% Define domain size
x_min = 0; x_max = 100;
y_min = 0; y_max = 100;
z_min = 0; z_max = 100;

% Define mesh
numElementsX = 2; % Elements in x-direction
numElementsY = 2; % Elements in y-direction
numElementsZ = 2; % Elements in z-direction

% Define polynomial degrees of the elements
p = 3;
pValues = p * ones(numElementsX, numElementsY, numElementsZ);

% Define Young's moduli of the elements
E = 206.9; 
EValues = E * ones(numElementsX, numElementsY, numElementsZ);

% Define Poisson ratios of the elements
nu = 0.29;
nuValues = nu * ones(numElementsX, numElementsY, numElementsZ);

% Define Dirichlet Boundary Conditions
DirichletBCs = [1, 1, 1, 1, 0, 0, 1; ... % displacements in z
                1, 2, 1, 1, 0, 0, 1; ...
                2, 1, 1, 1, 0, 0, 1; ...
                2, 2, 1, 1, 0, 0, 1; ...
                1, 1, 1, 2, 0, 1, 0; ... % displacements in y
                1, 1, 2, 2, 0, 1, 0; ...
                2, 1, 1, 2, 0, 1, 0; ...
                2, 1, 2, 2, 0, 1, 0; ...
                1, 1, 1, 5, 1, 0, 0; ... % displacements in x
                1, 1, 2, 5, 1, 0, 0; ...
                1, 2, 1, 5, 1, 0, 0; ...
                1, 2, 2, 5, 1, 0, 0];

% Define Neumann Boundary Conditions
NeumannBCs = [1, 1, 2, 6, 0, 0, 0.2; ... % loads in z
              1, 2, 2, 6, 0, 0, 0.2; ...
              2, 1, 2, 6, 0, 0, 0.2; ...
              2, 2, 2, 6, 0, 0, 0.2; ...
              1, 2, 1, 4, 0, 0.2, 0; ... % loads in y
              1, 2, 2, 4, 0, 0.2, 0; ...
              2, 2, 1, 4, 0, 0.2, 0; ...
              2, 2, 2, 4, 0, 0.2, 0; ...
              2, 1, 1, 3, 0.2, 0, 0; ... % loads in x
              2, 1, 2, 3, 0.2, 0, 0; ...
              2, 2, 1, 3, 0.2, 0, 0; ...
              2, 2, 2, 3, 0.2, 0, 0];

% === Step 2: Generate Mesh
[elements] = generateMesh3D(x_min, x_max, y_min, y_max, z_min, z_max, ...
                            numElementsX, numElementsY, numElementsZ, ...
                            pValues, EValues, nuValues);

% === Step 3: Compute Stiffness Matrix
max_depth = 3;
void_id = 7; % spherical void
K_stiffness_3D = assembleFCMStiffness3D(elements, ...
                    @(x,y,z) isInVoid3D(x,y,z,void_id), max_depth, false);

% === Step 4: Compute Flux Matrix
K_flux_3D = arda_GetFlux(elements);

% === Step 5: Apply Dirichlet Boundary Conditions
P_BCs = 1e8; % penalty factor for BCs
K_BCs_3D = applyDirichletBCs3D(DirichletBCs, elements, P_BCs);

% === Step 6: Apply Neumann Boundary Conditions
F_3D = applyNeumannBCs3D(NeumannBCs, numElementsX, ...
                         numElementsY, numElementsZ, pValues, elements);

% === Step 7: System Assembly
P_flux = 1e8; % penalty factor for fluxes
K_final_3D = K_stiffness_3D + P_flux * K_flux_3D + K_BCs_3D;

% === Step 8: Solve System
fprintf("\nSolving the system ...");
U_3D = K_final_3D \ F_3D;
strain_energy = computeStrainEnergy(K_final_3D, U_3D);
fprintf("\nSystem solved.");
fprintf("\nstrain energy = %10.4f\n", strain_energy)

% === Step 9: Postprocessing
postprocessor(U_3D, elements, E, nu, ...
    x_min, x_max, y_min, y_max, z_min, z_max, ...
    @(x,y,z) 1-isInVoid3D(x,y,z,void_id));

% delete(gcp);

% Save K_stiffness_3D to an Excel file
%filename = 'K_stiffness_3D.xlsx';
%writematrix(K_stiffness_3D, filename);
%fprintf("\nStiffness matrix saved to %s\n", filename);

% Save K_flux_3D to an Excel file
%filename = 'K_flux_3D.xlsx';
%writematrix(K_flux_3D, filename);
%fprintf("\nFlux matrix saved to %s\n", filename);
