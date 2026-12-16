function g = dny(x, y, m, gam)
%DNY  d n/d y for n = 1 + (1+gam) m / r, r = sqrt(x^2 + y^2).
g = -(1 + gam)*m*y./(x.^2 + y.^2).^1.5;
end
