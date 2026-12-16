function r = rstar_to_r(rs)
%RSTAR_TO_R  Invert the tortoise coordinate r* = r + 2 ln(r/2 - 1) (units G = c = M = 1).
%   Newton iteration in y = ln(r - 2), vectorized.
y = zeros(size(rs));
big = rs > 4;
y(big) = log(rs(big));
y(~big) = (rs(~big) - 2)/2 + log(2);
for it = 1:60
    x = exp(y);
    g = x + 2 + 2*(y - log(2)) - rs;
    y = y - g./(x + 2);
end
r = 2 + exp(y);
end
