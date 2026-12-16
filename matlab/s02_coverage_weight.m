%S02_COVERAGE_WEIGHT  Section 2.7 and Table 5.16: incomplete coverage, Narlikar weight.
fprintf('\n== S02  Incomplete coverage and the Narlikar weight (Section 2.7, Table 5.16) ==\n');
w = @(f, p) (f - p)./(2 - f - p);

% static, time-symmetric local cover: (1-f, 1-p) -> T(1-f, 1-p) leaves w unchanged
f = 0.5; p = 0; T = [1 0.5 0.1 1e-3];
wc = w(1 - T*(1 - f), 1 - T*(1 - p));
check('Weight w for f = 1/2, p = 0', w(f, p), 1/3, 1e-15);
check('Static cover with transmission T = 1, 0.5, 0.1, 1e-3 keeps w', wc, [1 1 1 1]/3, 1e-12);
% opaque cover: limit depends on the ratio of transmissions to past and future
t = 1e-9; ratio = [0.5 1 2];
wl = w(1 - t*(1 - f), 1 - ratio*t*(1 - p));
check('Opaque-cover limits for T_p/T_f = 1/2, 1, 2', wl, [0 1/3 3/5], 1e-6);
% the rejected reading w(1-a)+a differs by a(1-w)
a = 0.5;
check('Rejected reading w(1-a)+a for a = 1/2 (vs correct 1/3)', w(f,p)*(1 - a) + a, 2/3, 1e-15);
check('w = 1 for f = 1 and any p < 1', w(1, [0 0.3 0.9]), [1 1 1], 1e-15);

% caps of future coverage about z: Mxx = Myy = (3/8) int_u^1 (1+v^2) dv, Mzz = (3/4) int_u^1 (1-v^2) dv
deg = [30 60 90 180];
for k = 1:numel(deg)
    u = cos(deg(k)*pi/180);
    Mxx(k) = 3/8*integral(@(v) 1 + v.^2, u, 1); %#ok<SAGROW>
    Mzz(k) = 3/4*integral(@(v) 1 - v.^2, u, 1); %#ok<SAGROW>
end
u = cos(deg*pi/180);
check('Cap integrals equal the analytic expressions', [Mxx Mzz], [(4 - 3*u - u.^3)/8, (2 - 3*u + u.^3)/4], 1e-12);
check('30 deg cap: Mxx, Mzz', [Mxx(1) Mzz(1)], [0.0940506 0.0128607], 5e-8);
check('60 deg cap: Mxx, Mzz', [Mxx(2) Mzz(2)], [0.296875 0.15625], 1e-9);
check('Hemisphere: Mxx = Mzz = 1/2', [Mxx(3) Mzz(3)], [0.5 0.5], 1e-12);
check('Complete coverage: M = 1', [Mxx(4) Mzz(4)], [1 1], 1e-12);
% LCDM without P4, Thomson scattering read as absorption (Table 5.1 depths)
f = 7.33e-4;
check('LCDM, transparent past (f = 7.33e-4): M = w = f/(2-f)', w(f, 0), 3.67e-4, 5e-7);
check('LCDM, opaque past (tau_past = 22.8): w', tanh((7.33e-4 - 22.8)/2), -1, 1e-9);
