% ---- (3D) Helper: Plot Solid Body with Void Cut ----
function plot_void_cut_body(Z_field, Z_alpha, ttl, cmapname, x_min, x_max, y_min, y_max, z_min, z_max, elements)

    figure('Name', [ttl ' (Void Cut Body)'], 'NumberTitle', 'off');
    ax = gca;
    hold on;

    NY = size(Z_field, 1); NX = size(Z_field, 2); NZ = size(Z_field, 3);
    [X, Y, Z] = meshgrid(linspace(x_min, x_max, NX), ...
                         linspace(y_min, y_max, NY), ...
                         linspace(z_min, z_max, NZ));
                         
    C_iso = 0.5; 
    
    fv_iso = isosurface(X, Y, Z, Z_alpha, C_iso);
    fv_caps = isocaps(X, Y, Z, Z_alpha, C_iso, 'above'); 

    if ~isempty(fv_iso.vertices)
        C_iso_data = interp3(X, Y, Z, Z_field, fv_iso.vertices(:,1), fv_iso.vertices(:,2), fv_iso.vertices(:,3));
    else
        C_iso_data = [];
    end
    
    C_caps_data = interp3(X, Y, Z, Z_field, fv_caps.vertices(:,1), fv_caps.vertices(:,2), fv_caps.vertices(:,3));

    if ~isempty(fv_iso.vertices)
        p_iso = patch('Vertices', fv_iso.vertices, 'Faces', fv_iso.faces, ...
                      'FaceVertexCData', C_iso_data, ... 
                      'FaceColor', 'interp', 'EdgeColor', 'none', ...
                      'FaceAlpha', 0.9,...
                      'FaceLighting', 'phong',...
                   'AmbientStrength', 0.6, 'DiffuseStrength', 0.8);
    else
        p_iso = [];
    end

    p_caps = patch('Vertices', fv_caps.vertices, 'Faces', fv_caps.faces, ...
                   'FaceVertexCData', C_caps_data, ... 
                   'FaceColor', 'interp', 'EdgeColor', 'none', ...
                   'FaceAlpha', 0.9,...
                   'FaceLighting', 'phong',...
                   'AmbientStrength', 0.6, 'DiffuseStrength', 0.8);
                   
    
    if ~isempty(p_iso)
        isonormals(X, Y, Z, Z_alpha, p_iso); 
    end
    isonormals(X, Y, Z, Z_alpha, p_caps); 
    
    axis on;                  
    view([-37.5, 30]);        
    ax.XLim = [x_min, x_max];
    ax.YLim = [y_min, y_max];
    ax.ZLim = [z_min, z_max];
    daspect([1 1 1]);         
    axis tight;
    
    camlight('headlight'); 
    lighting phong; 

    %max_val = max(Z_field(:));
    %min_val = min(Z_field(:)); 
    solid_mask = (Z_alpha > 0.5);
    if any(solid_mask(:))
        valid_data = Z_field(solid_mask);
        max_val = max(valid_data);
        min_val = min(valid_data);
    else
        max_val = max(Z_field(:));
        min_val = min(Z_field(:));
    end
    
    if min_val < -1e-6 && max_val > 1e-6 
        max_abs = max(abs(max_val), abs(min_val));
        ax.CLim = [-max_abs, max_abs];
    else 
        if min_val < 0.01 * max_val
             ax.CLim = [0, max_val];
        else
             ax.CLim = [min_val, max_val];
        end
    end
    
    colormap(cmapname); 
    colorbar;
    title(ttl);
    drawnow;
    
    % Element frame
    %fprintf('Drawing element wireframes (using plot3)...\n');
    %lighting(ax, 'none'); 
    edges = [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5; 1 5; 2 6; 3 7; 4 8];
    line_color = [0.1 0.1 0.1]; 
    line_style = '-';          

    for e = 1:numel(elements)
        El = elements(e);
        verts_raw = [El.nodes(1).x, El.nodes(1).y, El.nodes(1).z;
                     El.nodes(2).x, El.nodes(2).y, El.nodes(2).z;
                     El.nodes(3).x, El.nodes(3).y, El.nodes(3).z;
                     El.nodes(4).x, El.nodes(4).y, El.nodes(4).z;
                     El.nodes(5).x, El.nodes(5).y, El.nodes(5).z;
                     El.nodes(6).x, El.nodes(6).y, El.nodes(6).z;
                     El.nodes(7).x, El.nodes(7).y, El.nodes(7).z;
                     El.nodes(8).x, El.nodes(8).y, El.nodes(8).z];
        
        for i_edge = 1:size(edges, 1)
            idx1 = edges(i_edge, 1);
            idx2 = edges(i_edge, 2);
            plot3(ax, [verts_raw(idx1, 1), verts_raw(idx2, 1)], ...
                    [verts_raw(idx1, 2), verts_raw(idx2, 2)], ...
                    [verts_raw(idx1, 3), verts_raw(idx2, 3)], ...
                    'Color', line_color, 'LineStyle', line_style, 'LineWidth', 0.5);
        end
    end
    
    hold off;
end