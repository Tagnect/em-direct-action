%S17_FINITE_WIDTH_CONE  Section 2.17: light cone of small nonzero width (kernel of Bopp
%   and Feynman, symmetric profile): static potential, moments, form factor, minimum
%   time of transfer (Lean: DirectAction/FiniteWidth.lean).
fprintf('\n== S17  Light cone of finite width: potential and form factor (Section 2.17) ==\n');
hg = @(u) exp(-u.^2/2)/sqrt(2*pi);
check('Box profile: norm, first moment, second moment', ...
      [integral(@(u) 0.5 + 0*u, -1, 1) integral(@(u) 0.5*u, -1, 1) integral(@(u) 0.5*u.^2, -1, 1)], [1 0 1/3], 1e-12);
check('Gaussian profile: norm, first moment, second moment', ...
      [integral(hg, -Inf, Inf) integral(@(u) u.*hg(u), -Inf, Inf) integral(@(u) u.^2.*hg(u), -Inf, Inf)], [1 0 1], 1e-7);
check('Timelike-only box (h = 1 on [0, 1]): first moment 1/2 (term in Q^2)', integral(@(u) u, 0, 1), 0.5, 1e-15);
% static potential V = g(r/sqrt(eps))/r, finite at the origin
check('V(0) sqrt(eps): box 1, Gaussian 0.860', ...
      [fw_static_shape(1e-6, 'box')/1e-6 fw_static_shape(1e-6, 'gauss')/1e-6], [1 0.860], [1e-9 5e-4]);
rho = [20 50];
check('Box: (g - 1) 8 rho^4 / (3<u^2>) -> 1 at rho = 20, 50', (fw_static_shape(rho, 'box') - 1).*8.*rho.^4, [1 1], 2e-3);
check('Gaussian: (g - 1) 8 rho^4 / (3<u^2>) -> 1 at rho = 20', (fw_static_shape(20, 'gauss') - 1)*8*20^4/3, 1, 2e-2);
% no term in Q^2: int rho (g - 1) d rho = 0
fm = @(r) r.*(fw_static_shape(r, 'box') - 1); br = [0 1 2 10 100 1000]; m1 = 1/(16*br(end)^2);   % analytic tail
for i = 1:numel(br) - 1, m1 = m1 + integral(fm, br(i), br(i+1), 'AbsTol', 1e-14, 'RelTol', 1e-12); end
check('Box: int rho (g - 1) d rho = 0 (no Q^2 term in the form factor)', m1, 0, 1e-6);
% spacelike form factor from the potential against the timelike transform (table)
Fbt = fw_form_factor_table('box'); Fgt = fw_form_factor_table('gauss');
qs = [0.1 0.3714 0.5 0.7115 1 1.5 2 3 5];
Fsb = fw_form_factor_spacelike(qs, 'box');
check('Box: |F_timelike - F_spacelike| at 9 momenta up to q = 5', max(abs(Fbt(qs) - Fsb)), 0, 3.4e-5);
qg = [0.5 1 2];
Fsg = fw_form_factor_spacelike(qg, 'gauss');
check('Gaussian: |F_timelike - F_spacelike| at q = 0.5, 1, 2', max(abs(Fgt(qg) - Fsg)), 0, 3.4e-5);
check('Box: 1 - F = 1% at q = 0.7115 and 0.1% at q = 0.3714', 1 - Fsb([4 2]), [0.01 0.001], [2e-5 3e-6]);
% timelike factor directly from the second moment W of the subtracted kernel
% (W' = r V, so F_t = F_s for every constant width whose boundary term W(r) sin(x r)
% vanishes at large r; review of 18 Dec 2026), and the closed form of the box,
% F(x) = -K_2(x) - (pi/2) Y_2(x), x = Q sqrt(eps)
Wb = @(r) ((r.^2 + 1).^1.5 - max(r.^2 - 1, 0).^1.5)/3 - r;
xs = [0.5 1 2]; Ftw = zeros(size(xs));
for k = 1:numel(xs)
    br = [0 1 2 4 8 16 32 64 128 200]; acc = 0;
    for i = 1:numel(br) - 1
        acc = acc + integral(@(r) Wb(r).*cos(xs(k)*r), br(i), br(i+1), 'AbsTol', 1e-11, 'RelTol', 1e-9);
    end
    Ftw(k) = 1 - xs(k)^2*acc;
end
Fcl = -besselk(2, xs) - pi/2*bessely(2, xs);
check('Box: F_t from W against F_s and the closed form -K2 - (pi/2) Y2 (x = 0.5, 1, 2)', ...
      [max(abs(Ftw - fw_form_factor_spacelike(xs, 'box'))) max(abs(Fcl - Fbt(xs)))], [0 0], [1e-6 3.4e-5]);
% the real factor used for Drell-Yan is the transform of the time-symmetric kernel; the
% analytic continuation of the spacelike function to Q^2 -> -s - i0 is a different
% operation (review of 19 Dec 2026): B(-ix) = B(x) + (i pi/2)[J2(x) - I2(x)],
% whose imaginary part starts at -pi x^4/96 and grows as I2 (Section 2.17)
Bf = @(z) -besselk(2, z) - pi/2*bessely(2, z); xc = [1.839586 6.131954];
idn = Bf(-1i*xc) - (Bf(xc) + 1i*pi/2*(besselj(2, xc) - besseli(2, xc)));
check('Continuation identity B(-ix) = B(x) + (i pi/2)(J2 - I2) at x = 1.840, 6.132', max(abs(idn)), 0, 1e-10);
check('Imaginary part of the continuation at 3 and 10 TeV (sqrt(eps) = 1.21e-4 fm)', imag(Bf(-1i*xc)), [-0.37700 -84.0269], [5e-5 5e-4]);
check('Continuation: Im B(-ix)/(-pi x^4/96) -> 1 at x = 0.05', imag(Bf(-0.05i))/(-pi*0.05^4/96), 1, 1e-6);
% parity alone does not remove the term in Q^2 (review of 18 Dec 2026): the Cauchy
% profile h(u) = 1/(pi (1 + u^2)) is even and normalized but has no finite second
% moment. Then W(r) = Re sqrt(r^2 + i) - r, int_0^inf W dr = pi/8 and
% F = 1 - (pi/8) x^2 + o(x^2), while F_t = F_s still holds. The box and the Gaussian
% have finite second moments, and for them the term in Q^2 vanishes (checks above).
hcau = @(u) 1./(pi*(1 + u.^2));
habs = @(r) hypot(r.^2, 1);
Wcau = @(r) 0.5./((habs(r) + r.^2).*(sqrt((habs(r) + r.^2)/2) + r));   % Re sqrt(r^2+i) - r, stable
rVcau = @(r) -(1 - r.^2./(2*(habs(r) + r.^2)))./(habs(r).^2.*(1 + r.*sqrt((habs(r) + r.^2)/2)./habs(r)));
rr = [0 0.5 1 2 5]; Wd = zeros(size(rr));
for k = 1:numel(rr)
    Wd(k) = 2*(integral(@(t) t.^2.*hcau(t.^2 - rr(k)^2), 0, rr(k) + 5, 'AbsTol', 1e-13, 'RelTol', 1e-11) + ...
               integral(@(t) t.^2.*hcau(t.^2 - rr(k)^2), rr(k) + 5, Inf, 'AbsTol', 1e-13, 'RelTol', 1e-11)) - rr(k);
end
check('Cauchy profile: W(r) from the kernel against Re sqrt(r^2 + i) - r', max(abs(Wd - Wcau(rr))), 0, 1e-9);
br = [0 1 10 1000 Inf]; Ic = 0;
for i = 1:numel(br) - 1, Ic = Ic + integral(Wcau, br(i), br(i+1), 'AbsTol', 1e-14, 'RelTol', 1e-12); end
check('Cauchy profile: int_0^inf W dr = pi/8 (term in Q^2 present)', Ic, pi/8, 1e-10);
xCau = [0.5 0.1]; FtCau = zeros(size(xCau)); FsCau = FtCau; br = 0:20:4000;
for k = 1:numel(xCau)
    for i = 1:numel(br) - 1
        FtCau(k) = FtCau(k) + integral(@(r) Wcau(r).*cos(xCau(k)*r), br(i), br(i+1), 'AbsTol', 1e-14, 'RelTol', 1e-12);
        FsCau(k) = FsCau(k) - integral(@(r) rVcau(r).*sin(xCau(k)*r), br(i), br(i+1), 'AbsTol', 1e-14, 'RelTol', 1e-12)/xCau(k);
    end
end
check('Cauchy profile, x = 0.5 and 0.1: (1 - F_t)/x^2 and (1 - F_s)/x^2 (both tend to pi/8)', ...
      [FtCau FsCau], [0.360400 0.390406 0.360400 0.390406], 1e-6);
% a width that varies with distance breaks the exchange symmetry of t and r: width
% sqrt(eps) = a for r < a and null cone outside. Then F_s = 1 + M x^2 and F_t = 1 - M x^2
% to order x^2, with M = int_0^1 rho (rho sqrt(1 + rho^2) - 1) d rho
Mc = integral(@(r) r.*(r.*sqrt(1 + r.^2) - 1), 0, 1);
check('Width cut at r = a: coefficient M of x^2, closed form (3 sqrt2 - asinh 1)/8 - 1/2', Mc, (3*sqrt(2) - asinh(1))/8 - 0.5, 1e-12);
x = 0.5; sincx = @(t) sin(t)./t;
Fsc = 1 + x^2*integral(@(r) r.*(r.*sqrt(1 + r.^2) - 1).*sincx(x*r), 0, 1, 'AbsTol', 1e-14);
Ftc = 1 - x^2*integral(@(r) r.*(r.*sin(x*sqrt(1 + r.^2))/x - cos(x*r)), 0, 1, 'AbsTol', 1e-14);
check('Width cut at r = a, x = 0.5: F_s and F_t differ (term in Q^2 of opposite signs)', [Fsc Ftc Mc], [0.979925 1.019208 -0.079842], [1e-6 1e-6 1e-6]);
% energy scale and minimum time of transfer
hbarc = 0.1973269804;   % GeV fm
check('Energy scale hbar c / sqrt(eps) at sqrt(eps) = 1.21e-4 fm (TeV)', hbarc/1.21e-4/1e3, 1.6, 0.05);
L = [0.5 1 2 10]; e = 1;
check('Box: minimum time sqrt(max(0, L^2 - eps))/c: zero for L <= sqrt(eps), < L otherwise', ...
      real(sqrt(max(L.^2 - e, 0))), [0 0 sqrt(3) sqrt(99)], 1e-14);
% shift of the apparent proton radius: Delta r^2 = 12 eps^(3/2) I2 / a, I2 = 2/15 (box)
a_e = 52917.72109; mmu = 206.7682830; mp = 1836.15267343;
a_mu = a_e*(mp/(1 + mp))/(mmu*mp/(mmu + mp));
check('Bohr radius ratio, electronic to muonic hydrogen', a_e/a_mu, 186, 0.5);
check('Box at sqrt(eps) = 1.21e-4 fm: Delta r^2 in muonic hydrogen (fm^2)', 12*(1.21e-4)^3*(2/15)/a_mu, 1e-14, 0.1e-14);
