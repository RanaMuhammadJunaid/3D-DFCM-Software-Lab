%==========================================================================
% Author(s): Florian Seilersdorfer
%==========================================================================

function u = getNodalDispVec(elIDx, elIDy, elIDz, locNodeID, elements, U)

    % Input:
    % elIDx, elIDy, elIDz ... IDs uniquely specifying an element
    % locNodeID ... local node ID (according to cell convention!!!)
    % elements ... structure array containing the elements
    % U ... global displacement vector
    %
    % Output:
    % u ... nodal displacement vector [u_x; u_y; u_z]
    
    % initialize with zeros
    u = zeros(3, 1);
    
    % search specified element
    element = search_element(elIDx, elIDy, elIDz, elements);
    
    % get ids of nodal dofs
    u_x_id = element.nodes(locNodeID).dofs(1);
    u_y_id = element.nodes(locNodeID).dofs(2);
    u_z_id = element.nodes(locNodeID).dofs(3);
    
    % extract displacements from global displacement vector
    u(1) = U(u_x_id);
    u(2) = U(u_y_id);
    u(3) = U(u_z_id);

end

% ----- local helpers -----
function element = search_element(elIDx, elIDy, elIDz, elements)

    % Input: 
    % elIDx, elIDy, elIDz ... IDs to uniquely identify an element
    % elements ... structure array containing the elements
    % 
    % Output
    % element ... element (as structure) with specified IDs

    % loop over elements array
    for i = 1:length(elements)
        % extract current element
        element = elements(i);
        % check if current element is the one searched for
        if element.IDx == elIDx && element.IDy == elIDy && element.IDz == elIDz
            return % return from function if current element is the one searched for
        end
    end
    
    % set element to zero if searched element was not found (this will
    % cause the code to fail)
    element = 0;
    
    % print error to the console if searched element was not found
    fprintf("\nERROR: element with ID (%d, %d, %d) was not found!!!\n", elIDx, elIDy, elIDz);

end