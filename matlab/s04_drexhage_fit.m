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
% residuals are correlated along d (lag-one 0.77): standard error of F with a
% Newey-West (Bartlett) covariance, data ordered by distance, L = 4, 8, 12 lags
% (review of 19 Dec 2026; exploratory, the distance grid is irregular)
J = Ff.J; H = inv(J'*J); W = J.*Ff.res; seH = zeros(1, 3); Ls = [4 8 12];
for iL = 1:3
    V = W'*W;
    for j = 1:Ls(iL), C = W(j+1:end,:)'*W(1:end-j,:); V = V + (1 - j/(Ls(iL) + 1))*(C + C'); end
    Vb = H*V*H; seH(iL) = sqrt(Vb(3,3));
end
check('Free fraction: HAC standard error of F, L = 4, 8, 12', seH, [0.0227 0.0191 0.0173], 2e-4);
c = corrcoef(Ff.res(2:end), Ff.res(1:end-1));
check('Free fraction: lag-one correlation of residuals', c(1,2), 0.77, 0.005);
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
% Exploratory: empirical damping exp(-2 d/ell) of the reflected wave (Section 2.17).
% Best length ell = 3.10 um (hbar c/ell = 0.064 eV), Delta BIC = -18.5 against the
% undamped two-interface fit. This is NOT a photon mass: for a Proca photon of mass
% mu the optical wave stays propagating, k/k0 = sqrt(1 - (mu/hbar omega)^2).
n = numel(d); bic = @(s) n*log(s/n);
Md = zeros(n, 2); ell = 3104;
for k = 1:n, A = cps_coverage(d(k), P.eps_ag2, 1, P, ell); Md(k,:) = A(:,1)'; end
Fd = drexhage_fit(Md(:,1), Md(:,2), tau, 1/3, 1);
dB = bic(sum(Fd.res.^2)) + log(n) - bic(sum(F.res.^2));
check('Empirical damping, ell = 3.10 um: q, rms (us), Delta BIC', [Fd.p(2) Fd.rms dB], [0.8263 15.87 -18.48], [5e-4 0.01 0.02]);
Ma = Md; Mb = Md;
for k = 1:n
    A = cps_coverage(d(k), P.eps_ag2, 1, P, 0.9*ell); Ma(k,:) = A(:,1)';
    A = cps_coverage(d(k), P.eps_ag2, 1, P, 1.1*ell); Mb(k,:) = A(:,1)';
end
Fa = drexhage_fit(Ma(:,1), Ma(:,2), tau, 1/3, 1); Fb2 = drexhage_fit(Mb(:,1), Mb(:,2), tau, 1/3, 1);
check('Empirical damping: ell = 3.10 um is a minimum of the residual (0.9 ell, 1.1 ell higher)', ...
      [sum(Fa.res.^2) sum(Fb2.res.^2)] > sum(Fd.res.^2), [1 1], 0);
hc = 197.3269804; E = 1239.84198/P.lambda; mu = 0.064;   % eV, the value read as a mass before v1.0.4
check('hbar c/ell (eV) and Proca k/k0 at 612 nm for mu = 0.064 eV (propagating, no damping)', [hc/ell sqrt(1 - (mu/E)^2)], [0.0636 0.99950], [5e-5 5e-6]);
check('Empirical factor exp(-2 d/ell) at d = 500 nm', exp(-2*500/ell), 0.7244, 5e-4);
