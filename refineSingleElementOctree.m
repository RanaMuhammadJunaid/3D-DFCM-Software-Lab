function octree = refineSingleElementOctree(elementCoords, max_depth, voidFunction)
    % elementCoords: 8x3 matrix of node coordinates (hexahedron)
    % voidFunction: function handle, returns true if point is void

    octree.elements = {elementCoords};
    octree.cut_status = [check_cut_status3D(elementCoords, voidFunction)];

    for depth = 1:max_depth
        new_elements = {};
        new_status = [];
        for i = 1:length(octree.elements)
            el = octree.elements{i};
            if octree.cut_status(i)
                subcells = subdivideCell3D(el); % returns 8 sub-hexahedra
                for s = 1:8
                    new_elements{end+1} = subcells{s};
                    new_status(end+1) = check_cut_status3D(subcells{s}, voidFunction);
                end
            else
                new_elements{end+1} = el;
                new_status(end+1) = octree.cut_status(i);
            end
        end
        octree.elements = new_elements;
        octree.cut_status = new_status;
    end
end
