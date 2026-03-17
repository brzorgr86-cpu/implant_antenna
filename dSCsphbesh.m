function hs = dSCsphbesh(nu, x)
% returns the spherical Bessel functions jnu(x)
% x is a vector or it may be a matrix if nu is a scalar
% if nu is a row and x a column vector, the output js is a matrix

hs=SCsphbesh(nu-1,x)-nu./(x).*SCsphbesh(nu,x);