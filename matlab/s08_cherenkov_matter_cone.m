%S08_CHERENKOV_MATTER_CONE  Section 2.11, Table 5.10: Cherenkov threshold in a uniaxial vacuum.
fprintf('\n== S08  Cherenkov condition and matter cone (Section 2.11, Table 5.10) ==\n');
% eps = diag(2,2,3), mu = 1: ordinary sheet 2 w^2 = k^2; extraordinary 6 w^2 = 2kx^2+2ky^2+3kz^2.
% A uniform charge with velocity v radiates iff some k has v.khat > u_phase(khat).
% Limiting speed along theta_v: v_lim = min over khat (khat.vhat > 0) of u(khat)/(khat.vhat).
uo = @(th) (1/sqrt(2))*ones(size(th));
ue = @(th) sqrt((2*sin(th).^2 + 3*cos(th).^2)/6);
thk = linspace(0, pi, 200001);
tv = [0 30 60 90]*pi/180; vo = zeros(size(tv)); ve = vo;
for j = 1:numel(tv)
    c = cos(thk - tv(j)); ok = c > 1e-9;
    vo(j) = min(uo(thk(ok))./c(ok)); ve(j) = min(ue(thk(ok))./c(ok));
end
ray = 1./sqrt(3*sin(tv).^2 + 2*cos(tv).^2);     % ray surface (dual of the Fresnel surface)
check('Ordinary sheet: limiting speed at 0, 30, 60, 90 deg', vo, 0.7071*[1 1 1 1], 1e-4);
check('Extraordinary sheet: numerical limiting speed', ve, [0.7071 0.6667 0.6030 0.5774], 1e-4);
check('Extraordinary sheet: ray surface 1/sqrt(3 sin^2 + 2 cos^2)', ve, ray, 1e-6);
% isotropic vacuum: the limit is exactly c
c = cos(thk); ok = c > 1e-9;
check('Isotropic vacuum: limiting speed', min(1./c(ok)), 1, 1e-9);
% Frank-Tamm: spectrum proportional to w [1 - 1/(beta^2 n^2)] above threshold, zero at and below it
n = 1.5; ft = @(w, b) (b*n > 1)*w*(1 - 1/(b*n)^2);
check('Frank-Tamm: zero below and at threshold (beta = 0.6, 1/n)', [ft(1, 0.6) ft(1, 1/n)], [0 0], 1e-15);
check('Frank-Tamm: linear in w above threshold (beta = 0.8)', ft(2, 0.8)/ft(1, 0.8), 2, 1e-12);
