function M = cps_coverage(d, eps2, eps3, P, ell)
%CPS_COVERAGE  Coverage tensor components of a dipole in a planar spacer.
%   M = cps_coverage(d, eps2, eps3, P) returns a 2x3 matrix
%       [M_perp_total, M_perp(s<1), M_perp(s>1);
%        M_par_total,  M_par(s<1),  M_par(s>1)]
%   for a dipole in a spacer (permittivity P.eps1) at distance d (nm) from a
%   medium eps2 (the metal), with the other side of the dipole plane in contact
%   with eps3 (air: eps3 = 1; a single interface: eps3 = P.eps1).
%   Formulas of Section 2.7 (Chance, Miller, Prock and Silbey, 1975), with
%   s = k_parallel/k1 and the real variable t = sqrt(|1 - s^2|) on each sector.
%   Optional ell (nm): an empirical damping exp(-2 d/ell) of the wave reflected by
%   the metal (used only for the exploratory fit of Section 2.17; it is NOT the
%   Proca dispersion, which leaves a propagating optical wave undamped).
if nargin < 5, ell = Inf; end
eps1 = P.eps1;
damp = exp(-2*d/ell);
kd = 2*pi*P.n1*d/P.lambda;
two = (eps3 ~= eps1);
opts = {'AbsTol', 1e-11, 'RelTol', 1e-10};
M = zeros(2, 3);
for k = 1:2
    perp = (k == 1);
    fp = @(t) integrand(t, false, perp, eps1, eps2, eps3, kd, damp);
    fe = @(t) integrand(t, true,  perp, eps1, eps2, eps3, kd, damp);
    if two
        a = integral(fp, 0, 1, 'Waypoints', sqrt(1 - eps3/eps1), opts{:});
    else
        a = integral(fp, 0, 1, opts{:});
    end
    top = max(2, 28/kd);
    wp = [0.1 0.2 0.3 0.4 0.5 0.6 0.7 1.0 1.5];
    wp = wp(wp < top);
    b = integral(fe, 0, top, 'Waypoints', wp, opts{:});
    M(k, :) = [a + b, a, b];
end
end

function y = integrand(t, evan, perp, eps1, eps2, eps3, kd, damp)
if evan
    s2 = 1 + t.^2;  l1 = t;
else
    s2 = 1 - t.^2;  l1 = -1i*t;
end
[rs, rp] = refl(eps2, s2, l1, eps1);
[ts, tp] = refl(eps3, s2, l1, eps1);
z = exp(-2*l1*kd)*damp;
if perp
    a = 1.5*s2.*(1 - rp.*z).*(1 - tp)./(1 - rp.*tp.*z);
else
    a = 0.75*((1 + rs.*z).*(1 + ts)./(1 - rs.*ts.*z) + ...
              (1 - s2).*(1 + rp.*z).*(1 + tp)./(1 - rp.*tp.*z));
end
if evan, y = imag(a); else, y = real(a); end
end

function [rs, rp] = refl(e, s2, l1, eps1)
if e == eps1
    rs = zeros(size(s2)); rp = rs; return
end
l = -1i*sqrt(complex(e/eps1 - s2));
rs = (l1 - l)./(l1 + l);
rp = (eps1*l - e*l1)./(eps1*l + e*l1);
end
