function hs = SCsphbesh1(nu, x)
% returns the spherical Bessel functions jnu(x)
% x is a vector or it may be a matrix if nu is a scalar
% if nu is a row and x a column vector, the output js is a matrix

[nnu lnu] = size(nu);
[nx lx] = size(x);
xm = repmat(x, 1, lnu);
hs = x.*sqrt(pi ./(2* xm)) .* besselh(nu + 0.5,1, x);




