function [t, psi] = regge_wheeler(l, h, flat, tmax, robs)
%REGGE_WHEELER  Electromagnetic Regge-Wheeler equation on a double-null grid.
%   psi_{,uv} + V psi/4 = 0 with V = (1 - 2/r) l(l+1)/r^2 (Schwarzschild, M = 1),
%   or V = l(l+1)/r^2 with r = r* >= 0 and psi = 0 at r = 0 (flat space).
%   Diamond scheme (Gundlach, Price and Pullin, 1994):
%     psi_N = psi_E + psi_W - psi_S - (h^2/8) V_C (psi_E + psi_W),
%   marched along anti-diagonals u + v = const, so each step is vectorized.
%   Initial data: Gaussian ingoing pulse on u = 0, centre v = 100, width 4;
%   psi = 0 on v = 0. Returns psi at the observer r* = robs versus t = (u+v)/2.
Ni = round((tmax - robs)/h);           % u from 0 to tmax - robs
Nj = round((tmax + robs)/h);           % v from 0 to tmax + robs
m  = -Ni:Nj;                           % offset j - i; centre r* = m h/2
rs = m*h/2;
if flat
    r = rs; V = zeros(size(r)); pos = r > 0;
    V(pos) = l*(l+1)./r(pos).^2;
else
    r = rstar_to_r(rs); V = (1 - 2./r).*l*(l+1)./r.^2;
end
Vm = @(mm) V(mm + Ni + 1);
v0 = (0:Nj)*h; init = exp(-(v0 - 100).^2/(2*4^2));
mobs = round(2*robs/h);
D1 = nan(1, Ni + 1); D2 = D1;          % diagonals n-1 and n-2, indexed by i
D2(1) = init(1);                        % n = 0: point (0,0)
D1(1) = init(2); D1(2) = 0;             % n = 1: (0,1) and (1,0)
nmax = Ni + Nj;
t = zeros(1, ceil(nmax/2)); psi = t; cnt = 0;
for n = 2:nmax
    D = nan(1, Ni + 1);
    ilo = max(0, n - Nj); ihi = min(n, Ni);
    if ilo == 0, D(1) = init(n + 1); ilo = 1; end          % u = 0 line
    if ihi == n, D(n + 1) = 0; ihi = n - 1; end            % v = 0 line
    if ihi >= ilo
        i = ilo:ihi; mm = n - 2*i;
        S = D2(i); W = D1(i + 1); E = D1(i);
        D(i + 1) = E + W - S - (h^2/8)*Vm(mm).*(E + W);
        if flat
            z = mm <= 0; D(i(z) + 1) = 0;                   % regular centre r = 0
        end
    end
    if mod(n - mobs, 2) == 0
        io = (n - mobs)/2;
        if io >= 0 && io <= Ni && n - io <= Nj
            cnt = cnt + 1; t(cnt) = n*h/2; psi(cnt) = D(io + 1);
        end
    end
    D2 = D1; D1 = D;
end
t = t(1:cnt); psi = psi(1:cnt);
end
