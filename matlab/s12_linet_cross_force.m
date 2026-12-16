%S12_LINET_CROSS_FORCE  Section 2.15, Table 5.15: cross force on a two-charge dumbbell.
fprintf('\n== S12  Cross force in Schwarzschild, static Copson-Linet kernel (Section 2.15, Table 5.15) ==\n');
% Units M = G = c = q1 = q2 = 1. E = G_stat(x1, x2); force at fixed proper separation l,
% measured by a static observer at the centre: F = -dE/dr (local convention).
% Expected: F = alpha/l + beta + O(l), alpha = -1/(r^2 sqrt(1 - 2/r)), beta = 2/r^3.
% dE/dr is taken by complex-step differentiation (exact to rounding); the
% 1/l term is removed analytically and the O(l), O(l^2) terms by Richardson.
f  = @(r) 1 - 2./r;
s  = @(r) sqrt(r.*(r - 2)) + 2*acosh(sqrt(r/2));          % proper radial distance
hc = 1e-30;
rlist = [2.5 3 4 6 10 20 50];
betaR = zeros(2, numel(rlist)); betaT = betaR;
for mono = [1 0]
    for k = 1:numel(rlist)
        r = rlist(k); l0 = 1e-3*r;      % separation scaled with r
        tR = zeros(1, 3); tT = tR;
        for j = 0:2
            l = l0/2^j;
            % radial: endpoints at proper distance +-l/2 from the centre
            a = fzero(@(x) s(x) - s(r) - l/2, r + l/2*sqrt(f(r)));
            b = fzero(@(x) s(x) - s(r) + l/2, r - l/2*sqrt(f(r)));
            da = sqrt(f(a)/f(r)); db = sqrt(f(b)/f(r));
            dG = imag(linet_G(a + 1i*hc*da, b + 1i*hc*db, 0, mono))/hc;
            tR(j+1) = (-dG + 1/(l*r^2*sqrt(f(r))))*r^3;
            % transverse: both points at radius x, arc of proper length l (angle l/x)
            x = r + 1i*hc;
            dG = imag(linet_G(x, x, l./x, mono))/hc;
            tT(j+1) = (-dG + 1/(l*r^2*sqrt(f(r))))*r^3;
        end
        betaR(2 - mono, k) = (tR(1) - 6*tR(2) + 8*tR(3))/3;
        betaT(2 - mono, k) = (tT(1) - 6*tT(2) + 8*tT(3))/3;
    end
end
check('beta r^3/M, radial, r = 2.5M ... 50M (with Linet monopole)', betaR(1,:), 2*ones(1, 7), 1e-6);
check('beta r^3/M, transverse, r = 2.5M ... 50M (with Linet monopole)', betaT(1,:), 2*ones(1, 7), 1e-6);
check('Without the monopole term: beta r^3/M -> 0 (radial)', max(abs(betaR(2,:))), 0, 1e-6);
check('Without the monopole term: beta r^3/M -> 0 (transverse)', max(abs(betaT(2,:))), 0, 1e-6);
% alpha: weight of the interaction energy 1/l in the local field
r = 4; l = 1e-3;
x = r + 1i*hc; F = -imag(linet_G(x, x, l./x, 1))/hc;
alpha = -1/(r^2*sqrt(f(r)));
check('alpha l / (F l) -> 1 (weight of the interaction energy)', (F - 2/r^3)*l/alpha, 1, 1e-3);
% flat-space control: G = 1/|x1 - x2| has no constant term
% (M = 0: no 1/l weight term to remove)
Gflat = @(x, l) 1./(2*x.*sin(l./(2*x)));
tt = zeros(1, 3);
for j = 0:2
    l = 2e-3/2^j; tt(j+1) = -imag(Gflat(r + 1i*hc, l))/hc*r^3;
end
check('Flat-space control: beta = 0', (tt(1) - 6*tt(2) + 8*tt(3))/3, 0, 1e-9);
