%S03_MIRRORS  Section 2.7, Tables 5.2-5.4: perfect mirror, lossless and lossy silver.
fprintf('\n== S03  Mirrors: perfect, lossless and silver (Section 2.7, Tables 5.2-5.4) ==\n');
P = params();
% perfect mirror: numerical integral of p f against the closed forms
tab = [10 1.99055 0.01888; 100 1.32196 1.13100; 250 0.99873 0.80687];
for k = 1:3
    d = tab(k,1); x = 4*pi*P.n1*d/P.lambda;
    fperp = @(u) 0.75*(1 - u.^2).*abs(1 + exp(1i*x*u)).^2;
    fpar  = @(u) 0.375*(1 + u.^2).*abs(1 - exp(1i*x*u)).^2;
    num = [integral(fperp, 0, 1, 'AbsTol', 1e-13), integral(fpar, 0, 1, 'AbsTol', 1e-13)];
    ana = [1 + 3*(sin(x)/x^3 - cos(x)/x^2), 1 - 1.5*(sin(x)/x + cos(x)/x^2 - sin(x)/x^3)];
    check(sprintf('Perfect mirror %d nm: integral of p f = closed form', d), num, ana, 1e-11);
    check(sprintf('Perfect mirror %d nm: Table 5.2 values', d), ana, tab(k, 2:3), 6e-6);
end
% lossless metal, eps = -1e8: escaping power and surface mode
pub = [30 1.91621 0.16323; 100 1.32057 1.13115; 250 0.99733 0.80686; 500 1.01089 0.97665];
for k = 1:4
    a = lossless_mirror(pub(k,1), 1e8, P, 'perp');
    b = lossless_mirror(pub(k,1), 1e8, P, 'par');
    check(sprintf('eps=-1e8, %d nm: escaping power perp, par (Table 5.2)', pub(k,1)), [a(1) b(1)], pub(k,2:3), 6e-6);
    fprintf('         (info) %d nm: escaping + surface mode - perfect mirror = %.2e\n', pub(k,1), a(3) - a(4));
end
a = lossless_mirror(100, 1e8, P, 'perp');
check('Surface-mode residue at 100 nm (eps = -1e8)', a(2), 0.00141, 5e-6);
check('100 nm: perfect mirror - escaping power = surface mode (rel.)', (a(4) - a(1))/a(2), 1, 0.02);
for loss = [1e-4 1e-6]
    check(sprintf('Lossy quadrature -> residue, relative loss %g', loss), evanescent_lossy(100, 1e8, loss, P), a(2), 2e-6*a(2)/1e-3 + 2e-9);
end
a = lossless_mirror(100, 100, P, 'perp');
check('eps = -100, 100 nm: escaping part and total', [a(1) a(3)], [0.42 1.337], 5e-3);
check('eps = -100, lossy quadrature (1e-6) -> residue', evanescent_lossy(100, 100, 1e-6, P), a(2), 1e-6);

% silver, single interface, eps = -16 + 0.5i (Table 5.4)
dlist = [5 11 20 50 100 213 322 426];
tab4 = [15.12 0.78 14.34 5.54 0.24 5.30 8.74;
         5.71 0.72  4.99 1.10 0.31 0.79 2.64;
         4.35 0.63  3.73 0.78 0.43 0.35 1.97;
         2.75 0.32  2.42 1.06 0.88 0.18 1.62;
         1.33 0.05  1.28 1.44 1.35 0.09 1.40;
         0.96 0.64  0.32 0.79 0.77 0.02 0.85;
         1.01 0.93  0.08 1.15 1.14 0.01 1.10;
         1.00 0.97  0.02 0.89 0.89 0.002 0.92];
for k = 1:numel(dlist)
    C = channels(dlist(k), P.eps_ag1, P);
    got = [C.perp.total C.perp.prop C.perp.evan C.par.total C.par.prop C.par.evan C.iso];
    check(sprintf('Table 5.4, %3d nm: M_perp = s<1 + s>1, M_par, Tr M/3', dlist(k)), got, tab4(k,:), 0.005 + 1e-9);
    check(sprintf('Energy closure at %3d nm (escape + abs.prop - s<1)', dlist(k)), [C.perp.closure C.par.closure], [0 0], 1e-9);
    S(k) = C; %#ok<SAGROW>
end
pct = [S(2).perp.pctEvan S(2).perp.pctAbs S(3).perp.pctEvan S(3).perp.pctAbs S(4).perp.pctEvan S(4).perp.pctAbs S(5).perp.pctEvan S(5).perp.pctAbs];
check('Note to Table 5.4: % evanescent / absorbed at 11, 20, 50, 100 nm', pct, [87.4 87.6 85.6 85.9 88.2 88.7 96.4 97.4], 0.05);
check('100 nm: propagating sector 0.0480, of which 0.0131 enters the metal', [S(5).perp.prop S(5).perp.absProp], [0.0480 0.0131], 5e-5);

% Table 5.3: relative lifetime, isotropic orientation
tt = @(Miso, q) 1./(1 - q + q*Miso);
dl = [213 322 426 531 636];
tab3 = [1.118 1.151; 0.935 0.921; 1.055 1.069; 0.960 0.950; 1.036 1.046];
for k = 1:numel(dl)
    C = channels(dl(k), P.eps_ag1, P);
    check(sprintf('Table 5.3, %d nm: tau/tau0 for q = 0.69, 0.86', dl(k)), [tt(C.iso, 0.69) tt(C.iso, 0.86)], tab3(k,:), 5e-4);
end
Miso = @(d) iso_coverage(d, P.eps_ag1, P.eps1, P);
opt = optimset('TolX', 1e-6);
ext = [fminbnd(@(d) -tt(Miso(d), 0.75), 173, 253, opt), fminbnd(@(d) tt(Miso(d), 0.75), 282, 362, opt), ...
       fminbnd(@(d) -tt(Miso(d), 0.75), 386, 466, opt), fminbnd(@(d) tt(Miso(d), 0.75), 491, 571, opt), ...
       fminbnd(@(d) -tt(Miso(d), 0.75), 596, 676, opt)];
check('Continuous extrema of tau/tau0 (nm)', ext, [214.5 322.9 427.8 531.4 634.5], 0.06);
check('q = 0.75: tau/tau0 at 20, 11, 5 nm', [tt(S(3).iso, .75) tt(S(2).iso, .75) tt(S(1).iso, .75)], [0.579 0.449 0.147], 5e-4);
