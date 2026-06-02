function pairs = findOnes(matrix)
    % Find indices of all 1's in the matrix
    [rows, cols] = find(matrix == 1);

    % Combine into an Nx2 matrix of coordinate pairs
    pairs = [rows, cols];
end

