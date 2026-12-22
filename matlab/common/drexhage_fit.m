function F = drexhage_fit(Mperp, Mpar, tau, Fperp, first)
%DREXHAGE_FIT  Least-squares fit of tau = tau0/(1 - q + q*(F*Mperp + (1-F)*Mpar)).
%   Fperp = [] leaves the perpendicular fraction F free (third parameter).
%   first = index of the first data point used (1 = all points).
%   Unweighted least squares in microseconds with 0 <= q <= 1, 0 <= F <= 1.
%   tau0 enters linearly and is profiled out exactly; q (and F) are found by
%   bounded one-dimensional minimizations (fminbnd), which avoids local minima.
%   Formal standard errors assume independent errors of equal variance and
%   exactly known distances and optical constants.
idx = first:numel(tau);
y = tau(idx); u = Mperp(idx); v = Mpar(idx);
free = isempty(Fperp);
opt = optimset('TolX', 1e-12);
g = @(q, f) 1./(1 - q + q.*(f.*u + (1 - f).*v));
t0 = @(q, f) (g(q, f)'*y)/(g(q, f)'*g(q, f));
ssr = @(q, f) sum((y - t0(q, f)*g(q, f)).^2);
qbest = @(f) fminbnd(@(q) ssr(q, f), 0, 1, opt);
if free
    f = fminbnd(@(f) ssr(qbest(f), f), 0, 1, opt);
else
    f = Fperp;
end
q = qbest(f);
p = [t0(q, f), q]; if free, p = [p, f]; end
model = @(p) p(1)*g(p(2), pick(p, free, Fperp));
r = y - model(p);
atBound = q > 1 - 1e-6 || q < 1e-6 || (free && (f < 1e-6 || f > 1 - 1e-6));
np = numel(p); J = zeros(numel(y), np);
for k = 1:np
    h = 1e-6*max(1, abs(p(k))); e = zeros(1, np); e(k) = h;
    J(:, k) = (model(p + e) - model(p - e))/(2*h);
end
s2 = (r'*r)/(numel(r) - np);
F.p = p; F.res = r; F.rms = sqrt(mean(r.^2)); F.rmsPct = 100*F.rms/mean(y);
F.atBound = atBound; F.J = J;
if atBound, F.se = nan(1, np); else, F.se = sqrt(diag(inv(J'*J)*s2))'; end
end

function f = pick(p, free, Fperp)
if free, f = p(3); else, f = Fperp; end
end
