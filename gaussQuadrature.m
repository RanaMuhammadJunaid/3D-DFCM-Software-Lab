function [xi, w] = gaussQuadrature(n)
    [xi, w] = lgwt(n, -1, 1);
end
