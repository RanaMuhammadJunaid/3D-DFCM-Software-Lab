% Created: June 17, 2025 | Author: Atalay Ceber

function cut_status = check_cut_status3D(elementCoords, voidFunction)
    
    % define grid for checking cut status
    n = 6; 

    xi_vals   = linspace(-1, 1, n);
    eta_vals  = linspace(-1, 1, n);
    zeta_vals = linspace(-1, 1, n);
    
    isVoid = false(n, n, n);

    for i = 1:n
        for j = 1:n
            for k = 1:n
                % Map from parametric space (-1..1) to physical coords
                pt = mapToPhysical3D(xi_vals(i), eta_vals(j), zeta_vals(k), elementCoords);

                % Check if point lies inside any void
                isVoid(i,j,k) = voidFunction(pt(1),pt(2),pt(3));
            end
        end
    end

    % Determine if element is cut by checking if points are mixed inside/outside void
    if all(isVoid(:)) || all(~isVoid(:))
        cut_status = false;
    else
        cut_status = true;
    end
end


