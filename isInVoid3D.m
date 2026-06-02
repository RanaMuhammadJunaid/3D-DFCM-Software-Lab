%==========================================================================
% Author(s): Florian Seilersdorfer, Rana Muhammad Junaid
%==========================================================================

function inside = isInVoid3D(x, y, z, id)
    
    % Input:
    % x, y, z ... physical coordinates of the point of interest
    % id ... definition of the void geometry
    % 
    % Ouptut: 
    % inside ... boolean which is either 0 (= solid region) or 1 (= void
    %            region)

    % === Define void regions by ID ===
    switch id
        case 0
            % no void region
            inside = false;

        case 1 
            % fully void region
            inside = true;

        case 2 
            % spherical void with center = (1, 1, 1) and radius = 0.5
            inside = (x - 1).^2 + (y - 1).^2 + (z - 1).^2 <= 0.5^2;

        case 3
            % cuboid void 
            inside = (x >= 5) & (x <= 8) & (y > 2) & (y < 3) & (z > 1) & (z < 5);

        case 4
            % unified spherical and cuboid void
            inside_sphere = (x - 1).^2 + (y - 1).^2 + (z - 1).^2 <= 0.5^2;
            inside_cuboid = (x >= 2.5) & (x <= 3) & (y >= 0.75) & (y <= 1.75) & (z >= 0.5) & (z <= 2.5);
            inside = inside_sphere | inside_cuboid;

        case 5
            % cylindrical void in y-direction
            x0 = 100; z0 = 100;
            radius = 50; 
            inside = (x - x0)^2 + (z - z0)^2 <= radius^2;

        case 6 
            % cylindrical void in y-direction with decreasing radius
            x0 = 100; z0 = 100;
            y0 = 0; y1 = 200;
            radius_y0 = 50; radius_y1 = 25;
            radius = radius_y0 + (radius_y1 - radius_y0) / (y1 - y0) * (y - y0);
            inside = (x - x0)^2 + (z - z0)^2 <= radius^2;

        case 7 
            % spherical void
            x0 = 0; y0 = 0; z0 = 0;
            radius = 50;
            inside = (x -x0)^2 + (y - y0)^2 + (z - z0)^2 <= radius^2;

        otherwise
            inside = false;  % fallback
    end
end
