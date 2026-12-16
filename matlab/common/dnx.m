function g = dnx(x, y, m, gam)
%DNX  d n/d x for n = 1 + (1+gam) m / r, r = sqrt(x^2 + y^2).
g = -(1 + gam)*m*x./(x.^2 + y.^2).^1.5;
end
