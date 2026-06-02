%==========================================================================
% Author(s): Florian Seilersdorfer
%==========================================================================

function D = setUpLinElastElementMaterialMatrix(E, nu)
    
    % Input:
    % E ... Young's modulus
    % nu ... Poisoon ratio
    % 
    % Output:
    % D ... 3D element material matrix assuming an isotropic linear elastic
    %       material behaviour

    % compute Lame constants
    lambda = (E * nu) / ((1 + nu) * (1 - 2 * nu));
    mu     = E / (2 * (1 + nu));  % Shear modulus

    % initialize with zeros
    D = zeros(6, 6);

    % populate
    % normal stress - normal strain relations
    D(1:3, 1:3) = lambda;
    D(1,1) = D(1,1) + 2*mu;
    D(2,2) = D(2,2) + 2*mu;
    D(3,3) = D(3,3) + 2*mu;
    % shear stress - shear strain relations
    D(4,4) = mu;
    D(5,5) = mu;
    D(6,6) = mu;

    % display material matrix
    %disp(D);
end