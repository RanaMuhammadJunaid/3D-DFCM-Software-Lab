function K_global = assembleFCMStiffness3D(elements, voidFunction, max_depth, visualize)

    % assembleFCMStiffness3D: Build global stiffness matrix for 3D FCM
    % elements: struct array with fields cornerNodes (8 node indices) and p (polynomial order)
    % voidFunction: handle @(x,y,z) -> 1 for solid, 0 for void
    % max_depth: max octree subdivision depth
    % visualize: true/false to show refined octree cells

    fprintf("\nComputing the stiffness matrix ...");

    totalDOFs = 0;
    % number of elements in the entire system
    numElements = numel(elements);

    % Compute total number of DOFs
    for e = 1:numElements
        numModes = (elements(e).p + 1)^3;      % modes per element
        totalDOFs = totalDOFs + 3 * numModes; % 3 DOFs per mode in 3D
    end

    % Initialize global stiffness
    K_global = zeros(totalDOFs);
    offset = 0;

    % Storage for Gauss points and cells
    allVoidPts = [];
    allValidPts = [];
    allRefinedCells = {};
    K_elems = {};

    % Loop over elements
    for e = 1:numElements
        
        fprintf("\nProcessing element %d / %d ...\n", e, numElements)

        p = elements(e).p;
        numModes = (p + 1)^3;
        % extract nodal element coordinates
        % initialize elementCoords with zeros
        elementCoords = zeros(8,3);
        % assign values
        for node_counter = 1:8
            elementCoords(node_counter, :) = [elements(e).nodes(node_counter).x, ...
                                              elements(e).nodes(node_counter).y, ...
                                              elements(e).nodes(node_counter).z];
        end
        % display nodal coordinates of the element for debugging
        %fprintf('element coordinates of element %d \n', e);
        %disp(elementCoords);

        % set up element material matrix
        D = setUpLinElastElementMaterialMatrix(elements(e).E, elements(e).nu);
        
        % compute element stiffness matrix
        [K_elem, voidPts, validPts, refinedCells, vol] = ...
            computeElementStiffnessFCM3D(elementCoords, p, D, voidFunction, max_depth, visualize);

        fprintf('Element %d: integrated volume = %g', e, vol);

        % save local
        K_elems{e} = K_elem;
        % accumulate points and cells
        allVoidPts   = [allVoidPts;   voidPts];
        allValidPts  = [allValidPts;  validPts];
        allRefinedCells = [allRefinedCells, refinedCells];

        % assemble into block diag
        range = offset + (1:3*numModes);
        K_global(range, range) = K_elem;
        offset = offset + 3*numModes;
    end

    fprintf("\nFinished computation of the stiffness matrix.")

    % Visualize refined octree cells if requested
    if visualize
        figure; hold on; axis equal; grid on;
        title('All Refined Octree Subcells');
        xlabel('X'); ylabel('Y'); zlabel('Z');
        for i=1:numel(allRefinedCells)
            cell = allRefinedCells{i}; % [8x3] box corners
            drawOctreeBox(cell);
        end
        hold off;
    end

    % Compare norms of first two elements
    if numel(K_elems)>=2
        n1 = norm(K_elems{1}, 'fro');
        n2 = norm(K_elems{2}, 'fro');
        fprintf('\nNorm K1: %g, Norm K2: %g, Ratio: %g\n', n1, n2, n1/n2);
    end

    % Assign Gauss pts for debugging
    %assignin('base', 'voidPoints3D', allVoidPts);
    %assignin('base', 'validPoints3D', allValidPts);
end

%% Draw an octree box given its 8 corner points
function drawOctreeBox(corners)
    % corners: 8x3 in consistent order
    faces = [1 2 4 3; 5 6 8 7; 1 2 6 5; 3 4 8 7; 1 3 7 5; 2 4 8 6];
    for f = 1:size(faces,1)
        pts = corners(faces(f,:), :);
        patch('Vertices', corners, 'Faces', faces(f,:), 'FaceColor', 'none', 'EdgeColor', 'k');
    end
end
