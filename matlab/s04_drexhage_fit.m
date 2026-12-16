%S04_DREXHAGE_FIT  Section 2.7, Tables 5.17 and 5.21: fit to Drexhage's data.
fprintf('\n== S04  Fit to Drexhage''s data (Section 2.7, Tables 5.17, 5.21) ==\n');
P = params();
here = fileparts(mfilename('fullpath'));
D = dlmread(fullfile(here, '..', 'data', 'drexhage_table_5_21.csv'), ',', 2, 0);
d = D(:,1); tau = D(:,2); printed = D(:,3);
check('Table 5.21 has 96 points with increasing distance', [numel(d) all(diff(d) > 0)], [96 1], 0);
r = tau - printed;
check('Printed fit column: rms residual / mean (%)', 100*sqrt(mean(r.^2))/mean(tau), 2.3, 0.005);
check('Mean measured lifetime (us)', mean(tau), 777.6, 0.05);
check('Two points nearest the metal: share of squared residuals (%)', 100*(r(1:2)'*r(1:2))/(r'*r), 37, 0.5);

M2 = zeros(numel(d), 2); M1 = M2;
for k = 1:numel(d)
    A = cps_coverage(d(k), P.eps_ag2, 1, P);       M2(k,:) = A(:,1)';   % metal, spacer, air
    B = cps_coverage(d(k), P.eps_ag2, P.eps1, P);  M1(k,:) = B(:,1)';   % single interface
end
F = drexhage_fit(M2(:,1), M2(:,2), tau, 1/3, 1);
check('Random orientation: tau0 (us), q', F.p, [635.289 0.75580], [0.005 2e-5]);
check('Random orientation: formal errors of tau0, q', F.se, [2.80 0.0099], [0.02 2e-4]);
check('Random orientation: rms residual (us) and % of mean', [F.rms F.rmsPct], [17.89 2.3008], [0.01 2e-4]);
c = corrcoef(F.res(2:end), F.res(1:end-1));
check('Lag-one correlation of neighbouring residuals', c(1,2), 0.79, 0.005);
Fp = drexhage_fit(M2(:,1), M2(:,2), tau, 0, 1);
check('Parallel dipoles only: tau0, q, rms %', [Fp.p Fp.rmsPct], [759.17 0.5770 5.99], [0.05 5e-4 0.01]);
Fs = drexhage_fit(M2(:,1), M2(:,2), tau, 1, 1);
check('Perpendicular dipoles only: tau0, q, rms %', [Fs.p Fs.rmsPct], [565.45 0.4276 14.28], [0.05 5e-4 0.01]);
Ff = drexhage_fit(M2(:,1), M2(:,2), tau, [], 1);
check('Free perpendicular fraction: tau0, q, F', Ff.p, [624.24 0.76465 0.35976], [0.05 1e-4 1e-4]);
check('Free fraction: standard error of F and (F - 1/3)/se', [Ff.se(3) (Ff.p(3) - 1/3)/Ff.se(3)], [0.0114 2.32], [2e-4 0.01]);
check('Free fraction: rms %', Ff.rmsPct, 2.2391, 5e-4);
Fw = drexhage_fit(M2(:,1), M2(:,2), tau, [], 3);
check('Without the two points below 13 nm: F, its error, rms %', [Fw.p(3) Fw.se(3) Fw.rmsPct], [0.33811 0.0102 1.8052], [1e-4 2e-4 5e-4]);
G = drexhage_fit(M1(:,1), M1(:,2), tau, 1/3, 1);
check('Single interface, random orientation: rms %', G.rmsPct, 12.387, 0.005);
Gf = drexhage_fit(M1(:,1), M1(:,2), tau, [], 1);
check('Single interface, free fraction: F and q at the bound 1', [Gf.p(3) Gf.p(2)], [0.0615 1], [5e-4 1e-6]);
check('Single interface, free fraction: rms %', Gf.rmsPct, 4.28, 0.01);
% averaged rate versus integrated lifetime of a static mixture at 100 nm
A = cps_coverage(100, P.eps_ag2, 1, P); gp = (1 - .756 + .756*A(1,1))/635; gs = (1 - .756 + .756*A(2,1))/635;
check('100 nm: inverse mean rate and integrated lifetime (us)', [3/(gp + 2*gs) (1/gp + 2/gs)/3], [521.6 626.8], 0.05);
check('Two-interface components at 100 nm (M_perp, M_par)', A(:,1)', [0.48 1.69], 0.005);
