
function [N, dN] = hierarchical_shape_functions_1D(p, xi)
    % Generate hierarchical shape functions and their derivatives for 1D elements
    % Inputs:
    % p - Polynomial degree
    % xi - Evaluation points (array) in [-1, 1]
    % Outputs:
    % N - Shape function values at the points xi
    % dN - Derivatives of shape functions at the points xi
    % Number of shape functions
    N = zeros(p+1, length(xi));
    dN = zeros(p+1, length(xi));
    % Linear (corner) shape functions
    N(1, :) = 0.5 * (1 - xi); 
    % N1(ξ) = 1/2 * (1 - ξ)
    N(2, :) = 0.5 * (1 + xi); 
    % N2(ξ) = 1/2 * (1 + ξ)
    dN(1, :) = -0.5; 
    % dN1/dξ = -1/2
    dN(2, :) = 0.5; 
    % dN2/dξ = 1/2
    % Higher-order hierarchical (internal) shape functions
    for j = 2:p
        % Legendre polynomial L_j(ξ)
        Lj = legendre_poly(j, xi); 
        % L_j(ξ)
        Lj_minus_2 = legendre_poly(j-2, xi); 
        % L_{j-2}(ξ)
        % Hierarchical basis function φ_j(ξ)
        phi_j = (1 / sqrt(4*j - 2)) * (Lj - Lj_minus_2);
        N(j+1, :) = phi_j;
        % Derivative of φ_j(ξ) — uses nonsingular derivative routine
        dLj = legendre_poly_derivative(j, xi); 
        % L'_j(ξ)
        dLj_minus_2 = legendre_poly_derivative(j-2, xi); 
        % L'_{j-2}(ξ)
        dphi_j = (1 / sqrt(4*j - 2)) * (dLj - dLj_minus_2);
        dN(j+1, :) = dphi_j;
    end
end

function L = legendre_poly(n, x)
    % Compute the Legendre polynomial L_n(x) using recursion
    if n == 0
        L = ones(size(x)); 
        % L_0(x) = 1
    elseif n == 1
        L = x; % L_1(x) = x
    else
        % Bonnet’s recurrence: (n+1)L_{n+1} = (2n+1)x L_n - n L_{n-1}
        L = ((2*n - 1) * x .* legendre_poly(n-1, x) - (n - 1) * legendre_poly(n-2, x)) / n;
    end
end

function dL = legendre_poly_derivative(n, x)
    % Nonsingular computation of L'_n(x) using:
    % D_{k+1} = (2k+1) * P_k + D_{k-1}, with D_0=0, D_1=1.
    % This avoids division by (1 - x.^2) and is valid at x = ±1.
    if n == 0
        dL = zeros(size(x)); 
        % L_0'(x) = 0
        return
    elseif n == 1
        dL = ones(size(x)); 
        % L_1'(x) = 1
        return
    end
    % Initialize P_0, P_1 and D_0, D_1
    Pkm1 = ones(size(x)); 
    % P_0
    Pk = x; % P_1
    Dkm1 = zeros(size(x)); 
    % D_0
    Dk = ones(size(x)); 
    % D_1
    % Iterate k = 1 .. n-1 to get D_n
    for k = 1:(n-1)
        Dkp1 = (2*k + 1) .* Pk + Dkm1; 
        % D_{k+1}
        if k == n-1
            dL = Dkp1; 
            % This is D_n
            return
        end
        % Advance P via Bonnet’s recurrence
        Pkp1 = ((2*k + 1) .* x .* Pk - k .* Pkm1) / (k + 1);
        % Shift for next step
        Pkm1 = Pk; Pk = Pkp1;
        Dkm1 = Dk; Dk = Dkp1;
    end
end