%==========================================================================
% Author(s): Florian Seilersdorfer
%==========================================================================

function energy = computeStrainEnergy(K, U)

    % Input:
    % K ... system stiffness matrix
    % U ... system displacement vector
    %
    % Output:
    % energy ... strain energy norm (= 1/2 * U^T * K * U)

    energy = 1/2 * U' * K * U;

end