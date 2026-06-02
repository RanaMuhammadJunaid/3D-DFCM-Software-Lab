function strain_energy_material = postprocessor( ...
    U, elements, E, nu, ...
    x_min, x_max, y_min, y_max, z_min, z_max, materialScaleFunc)
    % 3D Field Postprocessing.
    % ======================= USER SWITCHES / TUNABLES =========================
    DO_UX_BODY = false; DO_UX_SLICE = false;
    DO_UY_BODY = false; DO_UY_SLICE = false;
    DO_UZ_BODY = true; DO_UZ_SLICE = false;
    DO_U_TOT_BODY = true;
    
    DO_EXX_BODY = false; DO_EXX_SLICE = false;
    DO_EYY_BODY = false; DO_EYY_SLICE = false;
    DO_EZZ_BODY = false; DO_EZZ_SLICE = false;
    DO_EXY_BODY = false; DO_EXY_SLICE = false;
    DO_EYZ_BODY = false; DO_EYZ_SLICE = false;
    DO_EXZ_BODY = false; DO_EXZ_SLICE = false;
    
    DO_SXX_BODY = false; DO_SXX_SLICE = false;
    DO_SYY_BODY = false; DO_SYY_SLICE = false;
    DO_SZZ_BODY = false; DO_SZZ_SLICE = false;
    DO_SXY_BODY = false; DO_SXY_SLICE = false;
    DO_SXZ_BODY = false; DO_SXZ_SLICE = false;
    DO_SYZ_BODY = false; DO_SYZ_SLICE = false;
    
    DO_SVM_BODY = true; DO_SVM_SLICE = false;
    
    % --- NEW: visual smoothing controls (purely cosmetic) ---
    SMOOTH_CONTOURS = true; % turn on/off smoothing
    SIGMA_PIX = 5; % Gaussian sigma (0.6–1.2 is gentle)
    
    USE_REGIONWISE_MASK = false; % recommended
    %NX = 300; NY = 300; NZ=300; % base contour grid resolution
    NX = 80; NY = 80; NZ=80; % Grid resolution for interpolation
    % --- NEW: visual smoothing controls (purely cosmetic) ---
    % Alpha thresholds (adapt to your materialScaleFunc)
    ALPHA_MID = 5.5; % split (soft vs stiff)
    ALPHA_SOFTMAX = 1.5; % soft <= this
    ALPHA_STIFFMIN = 9.5; % stiff >= this
    % ======================= INITIALIZATION ==================================
    fprintf("\nStarting the postprocessor ...");
    
    D = setUpLinElastElementMaterialMatrix(E, nu);
    num_elements = numel(elements);
    dof_start = zeros(num_elements,1,'uint32');
    dof_counter = uint32(1);
    for e = 1:num_elements
        p = elements(e).p;
        %p = p_values(elements(e).IDx, elements(e).IDy, elements(e).IDz);
        dof_start(e) = dof_counter;
        dof_counter = dof_counter + uint32(3*(p+1)^3);
    end
    % Scattered samples at Gauss points (global collectors)
    SAMPLES_X = []; SAMPLES_Y = []; SAMPLES_Z = [];
    UX = []; UY = []; UZ = []; UTOTAL = [];
    EXX = []; EYY = []; EXY = []; EZZ = []; EYZ = []; EXZ = [];
    SXX = []; SYY = []; SXY = []; SZZ = []; SYZ = []; SXZ = [];
    SVM = [];
    strain_energy_material = 0;
    
    % ---------------------------
    % ============================= MAIN LOOP =================================
    for e = 1:num_elements
        El = elements(e);
        p = El.p;
        %p = p_values(El.IDx, El.IDy, El.IDz);
        num_gl_points = p+1;
        %ids = El.cornerNodes(:);
        %xC = nodes(ids,2); yC = nodes(ids,3);
        xC = [El.nodes(1).x;El.nodes(2).x;El.nodes(3).x;El.nodes(4).x;El.nodes(5).x;El.nodes(6).x;El.nodes(7).x;El.nodes(8).x];
        yC = [El.nodes(1).y;El.nodes(2).y;El.nodes(3).y;El.nodes(4).y;El.nodes(5).y;El.nodes(6).y;El.nodes(7).y;El.nodes(8).y];
        zC = [El.nodes(1).z;El.nodes(2).z;El.nodes(3).z;El.nodes(4).z;El.nodes(5).z;El.nodes(6).z;El.nodes(7).z;El.nodes(8).z];
        [xi, wi] = gaussQuadrature(num_gl_points);
        [et, wj] = gaussQuadrature(num_gl_points);
        [ze, wk] = gaussQuadrature(num_gl_points);
        nm = (p+1)^3;
        nGP = num_gl_points^3;
        % Shape fns & derivs at all GPs
        Nmat = zeros(nm, nGP);
        dNdxi = zeros(nm, nGP);
        dNdeta = zeros(nm, nGP);
        dNdzeta = zeros(nm, nGP);
        idx = 1;
        for k = 1:num_gl_points
            for j = 1:num_gl_points
                for i = 1:num_gl_points
                    [N_i, dN_dxi, dN_deta, dN_dzeta] = hexaElementShapeFunctions(p, xi(i), et(j), ze(k));
                    Nmat(:,idx) = N_i;
                    dNdxi(:,idx) = dN_dxi;
                    dNdeta(:,idx) = dN_deta;
                    dNdzeta(:,idx) = dN_dzeta;
                    idx = idx + 1;
                end
            end
        end
        % Element DOFs slice
        e0 = double(dof_start(e)) - 1;
        ndof = 3*nm;
        if e0 + ndof > numel(U), error('Element %d DOFs exceed U length.', e); end
        %a_x = U(e0 + (1:2:ndof));
        %a_y = U(e0 + (2:2:ndof));
        a_x = U(e0 + (1:3:ndof));
        a_y = U(e0 + (2:3:ndof));
        a_z = U(e0 + (3:3:ndof));
        % Mapping (affine Jacobian)
        J = computeJacobian3D([xC, yC, zC], 0, 0, 0);
        J_inv = inv(J);
        detJ = abs(det(J));
        dNdx = J_inv(1,1)*dNdxi + J_inv(1,2)*dNdeta + J_inv(1,3)*dNdzeta;
        dNdy = J_inv(2,1)*dNdxi + J_inv(2,2)*dNdeta + J_inv(2,3)*dNdzeta;
        dNdz = J_inv(3,1)*dNdxi + J_inv(3,2)*dNdeta + J_inv(3,3)*dNdzeta;
        % Displacements at GPs
        ux = (Nmat' * a_x)'; % 1×nGP
        uy = (Nmat' * a_y)';
        uz = (Nmat' * a_z)';
        % Strains at GPs
        exx = (dNdx' * a_x)'; % 1×nGP
        eyy = (dNdy' * a_y)';
        ezz = (dNdz' * a_z)';
        exy = 0.5*((dNdx' * a_y)' + (dNdy' * a_x)');
        eyz = 0.5*((dNdy' * a_z)' + (dNdz' * a_y)');
        exz = 0.5*((dNdx' * a_z)' + (dNdz' * a_x)');
        % Map GP coords (bilinear)
        Xg = zeros(num_gl_points, num_gl_points, num_gl_points);
        Yg = zeros(num_gl_points, num_gl_points, num_gl_points);
        Zg = zeros(num_gl_points, num_gl_points, num_gl_points);
        idx = 1;
        for k = 1:num_gl_points
            for j = 1:num_gl_points
                for i = 1:num_gl_points
                    XI = xi(i); ETA = et(j); ZETA = ze(k);
                    %Xg(i,j) = xC(1)*(1-XI)*(1-ETA)/4 + xC(2)*(1+XI)*(1-ETA)/4 + ...
                    %xC(3)*(1+XI)*(1+ETA)/4 + xC(4)*(1-XI)*(1+ETA)/4;
                    %Yg(i,j) = yC(1)*(1-XI)*(1-ETA)/4 + yC(2)*(1+XI)*(1-ETA)/4 + ...
                    %yC(3)*(1+XI)*(1+ETA)/4 + yC(4)*(1-XI)*(1+ETA)/4;
                    % --- Trilinear Shape Functions N_I (I=1 to 8) ---
                    N_1 = (1-XI)*(1-ETA)*(1-ZETA)/8; % Node 1
                    N_2 = (1+XI)*(1-ETA)*(1-ZETA)/8; % Node 2
                    N_3 = (1+XI)*(1+ETA)*(1-ZETA)/8; % Node 3
                    N_4 = (1-XI)*(1+ETA)*(1-ZETA)/8; % Node 4
                    N_5 = (1-XI)*(1-ETA)*(1+ZETA)/8; % Node 5
                    N_6 = (1+XI)*(1-ETA)*(1+ZETA)/8; % Node 6
                    N_7 = (1+XI)*(1+ETA)*(1+ZETA)/8; % Node 7
                    N_8 = (1-XI)*(1+ETA)*(1+ZETA)/8; % Node 8
                    % --- Mapping Calculation ---
                    Xg(i,j,k) = N_1*xC(1) + N_2*xC(2) + N_3*xC(3) + N_4*xC(4) + ...
                        N_5*xC(5) + N_6*xC(6) + N_7*xC(7) + N_8*xC(8);
                    Yg(i,j,k) = N_1*yC(1) + N_2*yC(2) + N_3*yC(3) + N_4*yC(4) + ...
                        N_5*yC(5) + N_6*yC(6) + N_7*yC(7) + N_8*yC(8);
                    Zg(i,j,k) = N_1*zC(1) + N_2*zC(2) + N_3*zC(3) + N_4*zC(4) + ...
                        N_5*zC(5) + N_6*zC(6) + N_7*zC(7) + N_8*zC(8);
                    idx = idx + 1;
                end
            end
        end
        Xf = reshape(Xg,1,[]); Yf = reshape(Yg,1,[]); Zf = reshape(Zg,1,[]);
        % Material scaling, stresses, energy accumulation
        for k = 1:nGP
            xk = Xf(k); yk = Yf(k); zk = Zf(k);
            alpha = materialScaleFunc(xk, yk, zk);
            Dloc = alpha * D;
            ev = [exx(k); eyy(k); ezz(k); 2*exy(k); 2*eyz(k); 2*exz(k)];
            %ev = [exx(k); eyy(k); 2*exy(k)];
            sv = Dloc * ev; % [σxx; σyy; σzz; σxy_eng; σyz_eng; σxz_eng]
            sxx = sv(1); syy = sv(2); szz = sv(3);
            sxy = sv(4); syz = sv(5); sxz = sv(6);
            % GP weight
            ii = mod(k-1, num_gl_points) + 1;
            %jj = floor((k-1)/num_gl_points) + 1;
            jj = mod(floor((k-1)/num_gl_points), num_gl_points) + 1;
            kk = floor((k-1)/num_gl_points^2) + 1;
            w = wi(ii) * wj(jj) * wk(kk);
            % Accumulate strain energy (material-scaled)
            strain_energy_material = strain_energy_material + 0.5*(ev' * Dloc * ev) * detJ * w;
            % Stash samples
            SAMPLES_X(end+1,1) = xk; %#ok<AGROW>
            SAMPLES_Y(end+1,1) = yk; %#ok<AGROW>
            SAMPLES_Z(end+1,1) = zk; %#ok<AGROW>
            UX(end+1,1) = ux(k); %#ok<AGROW>
            UY(end+1,1) = uy(k); %#ok<AGROW>
            UZ(end+1,1) = uz(k); %#ok<AGROW>

            UTOT = sqrt( ux(k)^2 + uy(k)^2 + uz(k)^2 );
            UTOTAL(end+1,1) = UTOT; %#ok<AGROW>

            EXX(end+1,1) = exx(k); %#ok<AGROW>
            EYY(end+1,1) = eyy(k); %#ok<AGROW>
            EXY(end+1,1) = exy(k); %#ok<AGROW>
            EZZ(end+1,1) = ezz(k); %#ok<AGROW>
            EYZ(end+1,1) = eyz(k); %#ok<AGROW>
            EXZ(end+1,1) = exz(k); %#ok<AGROW>
    
            SXX(end+1,1) = sxx; %#ok<AGROW>
            SYY(end+1,1) = syy; %#ok<AGROW>
            SXY(end+1,1) = sxy; %#ok<AGROW>
            SZZ(end+1,1) = szz;
            SYZ(end+1,1) = syz;
            SXZ(end+1,1) = sxz;
            %SVM(end+1,1) = sqrt(sxx.^2 - sxx.*syy + syy.^2 + 3*sxy.^2); %#ok<AGROW>
            s_dev = 0.5 * ( (sxx-syy).^2 + (syy-szz).^2 + (szz-sxx).^2 );
            t_dev = 3 * (sxy.^2 + syz.^2 + sxz.^2);
            SVM(end+1,1) = sqrt(s_dev + t_dev);
        end
    end
    % ---------------------------------
    
    % Global background grid (for interpolation)
    
    % =========================== END MAIN LOOP ================================
    % Global background grid (for interpolation)
    [xq, yq, zq] = meshgrid(linspace(x_min,x_max,NX), linspace(y_min,y_max,NY), linspace(z_min,z_max,NZ));
    alpha_q = arrayfun(@(x,y,z) materialScaleFunc(x,y,z), xq, yq, zq);
    alpha_s = arrayfun(@(x,y,z) materialScaleFunc(x,y,z), SAMPLES_X, SAMPLES_Y, SAMPLES_Z);
    %----------------------------------------------------------------------------
    % ---- Helper: region-aware interpolation ----------
        function Z = interp_regionwise(samples)
            soft_idx = (alpha_s <= ALPHA_SOFTMAX);
            stiff_idx = (alpha_s >= ALPHA_STIFFMIN);
            
            F_soft = scatteredInterpolant(SAMPLES_X(soft_idx), SAMPLES_Y(soft_idx), SAMPLES_Z(soft_idx), samples(soft_idx), 'linear','nearest');
            F_stiff = scatteredInterpolant(SAMPLES_X(stiff_idx), SAMPLES_Y(stiff_idx), SAMPLES_Z(stiff_idx), samples(stiff_idx), 'linear','nearest');
            % ---------------------------------------
            
            Z_soft = F_soft(xq, yq, zq);
            Z_stiff = F_stiff(xq, yq, zq);
            Z_soft( alpha_q > ALPHA_MID) = NaN; % hard mask
            Z_stiff( alpha_q <= ALPHA_MID) = NaN;
            Z = Z_soft; m = ~isnan(Z_stiff); Z(m) = Z_stiff(m);
        end
    % ---- Helper: plain interpolation (if mask disabled) ----------------------
        function Z = interp_plain(samples)
            F = scatteredInterpolant(SAMPLES_X, SAMPLES_Y, SAMPLES_Z, samples, 'linear','nearest');
            % ---------------------------------------
            Z = F(xq,yq,zq);
        end
    
    % ----------------------------------------------------------------------------
    % ---- (3D) Helper: Post-process field (Smoothing/Upsampling) ----
    function Zout = postprocess_field(Zin)
        Zout = Zin;
        % Zout 80x80x80    
        if SMOOTH_CONTOURS && SIGMA_PIX > 0
            Zout = gaussian_smooth3d(Zout, SIGMA_PIX);
        end
    end
    
    % ---- (3D) Helper: Separable Gaussian smoothing ----------------
    function Zs = gaussian_smooth3d(Z, sigma)
        half = max(1, ceil(3*sigma));
        t = (-half:half);
        g = exp(-0.5*(t./sigma).^2); g = g / sum(g);
        
        Zs = Z; %from Z
    
        % Z axis (dim=3)
        g_z = reshape(g, 1, 1, length(g));
        Z_z_padded = cat(3, repmat(Zs(:,:,1), [1, 1, half]), Zs, repmat(Zs(:,:,end), [1, 1, half])); 
        Zs = convn(Z_z_padded, g_z, 'same'); 
        Zs = Zs(:, :, half+1:end-half);
    
        % Y axis (dim=1)
        g_y = reshape(g, length(g), 1, 1);
        Z_y_padded = cat(1, repmat(Zs(1, :, :), [half, 1, 1]), Zs, repmat(Zs(end, :, :), [half, 1, 1]));
        Zs = convn(Z_y_padded, g_y, 'same');
        Zs = Zs(half+1:end-half, :, :);
    
        % X axis (dim=2)
        g_x = reshape(g, 1, length(g), 1);
        Z_x_padded = cat(2, repmat(Zs(:, 1, :), [1, half, 1]), Zs, repmat(Zs(:, end, :), [1, half, 1]));
        Zs = convn(Z_x_padded, g_x, 'same');
        Zs = Zs(:, half+1:end-half, :);
    end
    
        function Z = build_field(samples)
            if USE_REGIONWISE_MASK
                Z = interp_regionwise(samples);
            else
                Z = interp_plain(samples);
            end
        end
    % ---- (3D) Helper: slice plot + export data ------------------------------------
        function plot_slice_and_export(Z3D, plane, index, label_prefix, cmapname)
            % 1. Slice extraction
            if plane == 'z' % X-Y Plane
                Z_slice = Z3D(:, :, index);
                dim1_name = 'X'; dim2_name = 'Y';
            elseif plane == 'y' % X-Z Plane
                Z_slice = squeeze(Z3D(index, :, :));
                dim1_name = 'X'; dim2_name = 'Z';
            elseif plane == 'x' % Y-Z Plane
                Z_slice = squeeze(Z3D(:, index, :));
                dim1_name = 'Y'; dim2_name = 'Z';
            else
                error('Invalid slice plane: use ''x'', ''y'', or ''z''.');
            end
            Zp = Z_slice; % Use raw slice for plotting (no smoothing)
            figure('Name',[label_prefix ' ' plane '-Slice'],'NumberTitle','off');
            % Core plotting: Imagesc for 2D map
            imagesc(Zp);
            axis equal tight; view(2);
            if nargin >= 5, colormap(cmapname); else, colormap(parula); end
            colorbar;
            title(sprintf('%s slice at %s-index %d', label_prefix, plane, index));
            xlabel(dim1_name); ylabel(dim2_name);
    
            grid(gca,'off');
            set(gcf,'Renderer','painters');
        end
    % ============================ 3D VISUALIZATION PARAMETERS =====================
    % Define parameters before function calls
    % Assumes Z_FIELD_SIZE is defined by build_field(UX)
    Z_FIELD_SIZE = size(build_field(UX), 3); % Get Z-dimension
    SLICE_PLANE = 'z';                   % Slice plane: Cut on Z-axis (X-Y plane)
    SLICE_INDEX = ceil(Z_FIELD_SIZE / 2); % Slice position: Middle index
    % ==============================================================================
    % ============================== Ux / Uy / Uz (3D) =============================
    if DO_UX_BODY
        Zux3D_raw = build_field(UX); 
        Zux3D_smooth = postprocess_field(Zux3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zux3D_smooth, Zalpha3D, 'U_{x} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_UX_SLICE
        Zux3D_raw = build_field(UX); 
        Zux3D_smooth = postprocess_field(Zux3D_raw);
        plot_slice_and_export(Zux3D_smooth, SLICE_PLANE, SLICE_INDEX, 'U_{x} Slice', 'parula');
    end
    if DO_UY_BODY
        Zuy3D_raw = build_field(UY); 
        Zuy3D_smooth = postprocess_field(Zuy3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zuy3D_smooth, Zalpha3D, 'U_{y} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_UY_SLICE
        Zuy3D_raw = build_field(UY); 
        Zuy3D_smooth = postprocess_field(Zuy3D_raw);
        plot_slice_and_export(Zuy3D_smooth, SLICE_PLANE, SLICE_INDEX, 'U_{y} Slice', 'parula');
    end
    if DO_UZ_BODY
        Zuz3D_raw = build_field(UZ); 
        Zuz3D_smooth = postprocess_field(Zuz3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zuz3D_smooth, Zalpha3D, 'U_{z} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_UZ_SLICE
        Zuz3D_raw = build_field(UZ); 
        Zuz3D_smooth = postprocess_field(Zuz3D_raw);
        plot_slice_and_export(Zuz3D_smooth, SLICE_PLANE, SLICE_INDEX, 'U_{z} Slice', 'parula');
    end
    if DO_U_TOT_BODY  
        Zutot3D_raw = build_field(UTOTAL);
        Zutot3D_smooth = postprocess_field(Zutot3D_raw);
        Zalpha3D = alpha_q;    
        plot_void_cut_body(Zutot3D_smooth, Zalpha3D, 'U_{tot} Body', 'jet', ...
            x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    % ============================== Strains (3D) ==================================
    if DO_EXX_BODY
        Zexx3D_raw = build_field(EXX); 
        Zexx3D_smooth = postprocess_field(Zexx3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zexx3D_smooth, Zalpha3D, '\epsilon_{xx} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_EXX_SLICE
        Zexx3D_raw = build_field(EXX); 
        Zexx3D_smooth = postprocess_field(Zexx3D_raw);
        plot_slice_and_export(Zexx3D_smooth, SLICE_PLANE, SLICE_INDEX, '\epsilon_{xx} Slice', 'parula');
    end
    if DO_EYY_BODY
        Zeyy3D_raw = build_field(EYY); 
        Zeyy3D_smooth = postprocess_field(Zeyy3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zeyy3D_smooth, Zalpha3D, '\epsilon_{yy} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_EYY_SLICE
        Zeyy3D_raw = build_field(EYY); 
        Zeyy3D_smooth = postprocess_field(Zeyy3D_raw);
        plot_slice_and_export(Zeyy3D_smooth, SLICE_PLANE, SLICE_INDEX, '\epsilon_{yy} Slice', 'parula');
    end
    if DO_EZZ_BODY
        Zezz3D_raw = build_field(EZZ); 
        Zezz3D_smooth = postprocess_field(Zezz3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zezz3D_smooth, Zalpha3D, '\epsilon_{zz} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_EZZ_SLICE
        Zezz3D_raw = build_field(EZZ); 
        Zezz3D_smooth = postprocess_field(Zezz3D_raw);
        plot_slice_and_export(Zezz3D_smooth, SLICE_PLANE, SLICE_INDEX, '\epsilon_{zz} Slice', 'parula');
    end
    
    if DO_EXY_BODY
        Zexy3D_raw = build_field(EXY); 
        Zexy3D_smooth = postprocess_field(Zexy3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zexy3D_smooth, Zalpha3D, '\epsilon_{xy} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_EXY_SLICE
        Zexy3D_raw = build_field(EXY); 
        Zexy3D_smooth = postprocess_field(Zexy3D_raw);
        plot_slice_and_export(Zexy3D_smooth, SLICE_PLANE, SLICE_INDEX, '\epsilon_{xy} Slice', 'parula');
    end
    if DO_EXZ_BODY
        Zexz3D_raw = build_field(EXZ); 
        Zexz3D_smooth = postprocess_field(Zexz3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zexz3D_smooth, Zalpha3D, '\epsilon_{xz} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_EXZ_SLICE
        Zexz3D_raw = build_field(EXZ); 
        Zexz3D_smooth = postprocess_field(Zexz3D_raw);
        plot_slice_and_export(Zexz3D_smooth, SLICE_PLANE, SLICE_INDEX, '\epsilon_{xz} Slice', 'parula');
    end
    if DO_EYZ_BODY
        Zeyz3D_raw = build_field(EYZ); 
        Zeyz3D_smooth = postprocess_field(Zeyz3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zeyz3D_smooth, Zalpha3D, '\epsilon_{yz} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_EYZ_SLICE
        Zeyz3D_raw = build_field(EYZ); 
        Zeyz3D_smooth = postprocess_field(Zeyz3D_raw);
        plot_slice_and_export(Zeyz3D_smooth, SLICE_PLANE, SLICE_INDEX, '\epsilon_{yz} Slice', 'parula');
    end
    
    % ============================== Stresses (3D) =================================
    if DO_SVM_BODY
        Zsvm3D_raw = build_field(SVM); 
        Zsvm3D_smooth = postprocess_field(Zsvm3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zsvm3D_smooth, Zalpha3D, '\sigma_{vm} Body jet', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
        %save_name = 'SVM_BODY.png';
        %print(gcf, save_name, '-dpng', '-r300');
    end
    if DO_SVM_BODY
        Zsvm3D_raw = build_field(SVM); 
        Zsvm3D_smooth = postprocess_field(Zsvm3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zsvm3D_smooth, Zalpha3D, '\sigma_{vm} Body parula', 'parula', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_SVM_SLICE
        Zsvm3D_raw = build_field(SVM); 
        Zsvm3D_smooth = postprocess_field(Zsvm3D_raw);
        plot_slice_and_export(Zsvm3D_smooth, SLICE_PLANE, SLICE_INDEX, '\sigma_{vm} Slice parula', 'parula');
    end
    if DO_SVM_SLICE
        Zsvm3D_raw = build_field(SVM); 
        Zsvm3D_smooth = postprocess_field(Zsvm3D_raw);
        plot_slice_and_export(Zsvm3D_smooth, SLICE_PLANE, SLICE_INDEX, '\sigma_{vm} Slice jet', 'jet');
    end
    if DO_SXX_BODY
        Zsxx3D_raw = build_field(SXX); 
        Zsxx3D_smooth = postprocess_field(Zsxx3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zsxx3D_smooth, Zalpha3D, '\sigma_{xx} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_SXX_SLICE
        Zsxx3D_raw = build_field(SXX); 
        Zsxx3D_smooth = postprocess_field(Zsxx3D_raw);
        plot_slice_and_export(Zsxx3D_smooth, SLICE_PLANE, SLICE_INDEX, '\sigma_{xx} Slice', 'parula');
    end
    if DO_SYY_BODY
        Zsyy3D_raw = build_field(SYY); 
        Zsyy3D_smooth = postprocess_field(Zsyy3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zsyy3D_smooth, Zalpha3D, '\sigma_{yy} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_SYY_SLICE
        Zsyy3D_raw = build_field(SYY); 
        Zsyy3D_smooth = postprocess_field(Zsyy3D_raw);
        plot_slice_and_export(Zsyy3D_smooth, SLICE_PLANE, SLICE_INDEX, '\sigma_{yy} Slice', 'parula');
    end
    if DO_SZZ_BODY
        Zszz3D_raw = build_field(SZZ); 
        Zszz3D_smooth = postprocess_field(Zszz3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zszz3D_smooth, Zalpha3D, '\sigma_{zz} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_SZZ_SLICE
        Zszz3D_raw = build_field(SZZ); 
        Zszz3D_smooth = postprocess_field(Zszz3D_raw);
        plot_slice_and_export(Zszz3D_smooth, SLICE_PLANE, SLICE_INDEX, '\sigma_{zz} Slice', 'parula');
    end
    
    if DO_SXY_BODY
        Zsxy3D_raw = build_field(SXY); 
        Zsxy3D_smooth = postprocess_field(Zsxy3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zsxy3D_smooth, Zalpha3D, '\sigma_{xy} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_SXY_SLICE
        Zsxy3D_raw = build_field(SXY); 
        Zsxy3D_smooth = postprocess_field(Zsxy3D_raw);
        plot_slice_and_export(Zsxy3D_smooth, SLICE_PLANE, SLICE_INDEX, '\sigma_{xy} Slice', 'parula');
    end
    
    if DO_SXZ_BODY
        Zsxz3D_raw = build_field(SXZ); 
        Zsxz3D_smooth = postprocess_field(Zsxz3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zsxz3D_smooth, Zalpha3D, '\sigma_{xz} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_SXZ_SLICE
        Zsxz3D_raw = build_field(SXZ); 
        Zsxz3D_smooth = postprocess_field(Zsxz3D_raw);
        plot_slice_and_export(Zsxz3D_smooth, SLICE_PLANE, SLICE_INDEX, '\sigma_{xz} Slice', 'parula');
    end
    if DO_SYZ_BODY
        Zsyz3D_raw = build_field(SYZ); 
        Zsyz3D_smooth = postprocess_field(Zsyz3D_raw);
        Zalpha3D = alpha_q; 
        plot_void_cut_body(Zsyz3D_smooth, Zalpha3D, '\sigma_{yz} Body', 'jet', x_min, x_max, y_min, y_max, z_min, z_max, elements);
    end
    if DO_SYZ_SLICE
        Zsyz3D_raw = build_field(SYZ); 
        Zsyz3D_smooth = postprocess_field(Zsyz3D_raw);
        plot_slice_and_export(Zsyz3D_smooth, SLICE_PLANE, SLICE_INDEX, '\sigma_{yz} Slice', 'parula');
    end
    
    
    % ============================ SAVE + REPORT ===============================
    % save('Stress_Results.mat', ...
    %     'SAMPLES_X','SAMPLES_Y', ...
    %     'UX','UY','EXX','EYY','EXY','SXX','SYY','SXY','SVM');
    save('Output_Stress_Results.mat', ...
        'SAMPLES_X','SAMPLES_Y', 'SAMPLES_Z', ... % Save all sample coordinates
        'UX','UY','UZ', ... % Save all displacements
        'EXX','EYY','EZZ','EXY','EYZ','EXZ', ... % Save all strains
        'SXX','SYY','SZZ','SXY','SYZ','SXZ','SVM'); % Save all stresses and SVM
    fprintf('\nStrain energy for comparison: %.12f', strain_energy_material);
    assignin('base','strain_energy_material',strain_energy_material);
    
    fprintf("\nFinished the postprocessor.\n");

end