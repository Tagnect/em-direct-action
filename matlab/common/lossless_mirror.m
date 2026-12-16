function out = lossless_mirror(d, absEps, P, orientation)
%LOSSLESS_MIRROR  Dipole in a spacer (index P.n1) over a lossless metal, eps_m = -absEps.
%   Perpendicular: out = [escaping (radiative), guided (surface mode), total, perfect-mirror value]
%   Parallel:      out = [escaping, guided, total]
%   The surface-mode (guided) power is the residue of the narrow pole
%   (Ford and Weber, 1984, Section 3), which a plain quadrature omits.
b  = absEps/P.eps1;
t0 = 1/sqrt(b - 1);
kd = 2*pi*P.n1*d/P.lambda;
q  = @(u) 1i*sqrt(b + 1 - u.^2);
rp = @(u) (b*u + q(u))./(b*u - q(u));
rs = @(u) (u - q(u))./(u + q(u));
z  = @(u) exp(2i*kd*u);
res = 2*b^2*t0/(b^2 - 1);
wp = t0*[1 10 100]; wp = wp(wp < 1);
opts = {'AbsTol', 1e-12, 'RelTol', 1e-12};
if strcmp(orientation, 'perp')
    f = @(u) 0.75*(1 - u.^2).*abs(1 + rp(u).*z(u)).^2;
    ang = integral(f, 0, 1, 'Waypoints', wp, opts{:});
    guided = 1.5*pi*(1 + t0^2)*res*exp(-2*kd*t0);
    x = 2*kd;
    ideal = 1 + 3*(sin(x)/x^3 - cos(x)/x^2);
    out = [ang, guided, ang + guided, ideal];
else
    f = @(u) 0.375*(abs(1 + rs(u).*z(u)).^2 + u.^2.*abs(1 - rp(u).*z(u)).^2);
    ang = integral(f, 0, 1, 'Waypoints', wp, opts{:});
    guided = 0.75*pi*t0^2*res*exp(-2*kd*t0);
    out = [ang, guided, ang + guided];
end
end
