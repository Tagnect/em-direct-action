function C = channels(d, eps2, P)
%CHANNELS  Single interface: spectral partition and energy destination.
%   C.perp and C.par are structs with fields
%     total, prop (s<1), evan (s>1), escape (flux into the dielectric),
%     absorbed (total - escape), absProp (part of the propagating sector that
%     enters the metal), pctEvan, pctAbs.
%   C.iso = (M_perp + 2 M_par)/3, C.mirror = perfect-mirror values [perp par].
M = cps_coverage(d, eps2, P.eps1, P);
kd = 2*pi*P.n1*d/P.lambda;
eps1 = P.eps1;
v  = @(u) sqrt(eps2/eps1 - 1 + u.^2);
rp = @(u) (eps2*u - eps1*v(u))./(eps2*u + eps1*v(u));
rs = @(u) (u - v(u))./(u + v(u));
z  = @(u) exp(2i*kd*u);
opts = {'AbsTol', 1e-12, 'RelTol', 1e-12};
escP = integral(@(u) 0.75*(1 - u.^2).*abs(1 + rp(u).*z(u)).^2, 0, 1, opts{:});
absP = integral(@(u) 0.75*(1 - u.^2).*(1 - abs(rp(u)).^2), 0, 1, opts{:});
escS = integral(@(u) 0.375*(abs(1 + rs(u).*z(u)).^2 + u.^2.*abs(1 - rp(u).*z(u)).^2), 0, 1, opts{:});
absS = integral(@(u) 0.375*(1 - abs(rs(u)).^2 + u.^2.*(1 - abs(rp(u)).^2)), 0, 1, opts{:});
names = {'perp', 'par'}; esc = [escP escS]; ap = [absP absS];
for k = 1:2
    s.total = M(k,1); s.prop = M(k,2); s.evan = M(k,3);
    s.escape = esc(k); s.absorbed = s.total - s.escape; s.absProp = ap(k);
    s.pctEvan = 100*s.evan/s.total; s.pctAbs = 100*s.absorbed/s.total;
    s.closure = s.escape + s.absProp - s.prop;   % must vanish
    C.(names{k}) = s;
end
C.iso = (M(1,1) + 2*M(2,1))/3;
x = 2*kd;
C.mirror = [1 + 3*(sin(x)/x^3 - cos(x)/x^2), 1 - 1.5*(sin(x)/x + cos(x)/x^2 - sin(x)/x^3)];
end
