%S19_LHC_DILEPTON_CMS  Section 2.17: profile-likelihood fit of the cone of finite width
%   to the CMS lepton-pair spectra (CMS-EXO-19-019; HEPData ins1849964).
%   Optional pseudo-experiments: set s19_ntoys (e.g. 4000) before running; about
%   one minute per 100 toys in GNU Octave. Each toy draws Poisson counts at the
%   bound and Gaussian auxiliary measurements of the nuisances (true value 0), and
%   compares the tested point with the minimum between zero and that point.
%   The toys are generated at the grid point next above the bound,
%   sqrt(eps) = 1.2271e-4 fm (the bound itself is 1.2096e-4 fm).
fprintf('\n== S19  Fit to the CMS lepton-pair spectra, 13 TeV (Section 2.17) ==\n');
M = cms_model();
check('CMS inputs: 144 bins, 64 nuisance modes kept, 14 negative eigenvalues dropped', ...
      [numel(M.n) M.nkeep M.nneg], [144 64 14], 0);
sg = [0 logspace(log10(5e-6), log10(4e-4), 90)];
prof = {'box', 'gauss'}; Q = struct();
for ip = 1:2
    Ff = fw_form_factor_table(prof{ip});
    Ks = zeros(numel(M.n), numel(sg));
    for k = 1:numel(sg), Ks(:,k) = M.K(sg(k), Ff); end
    Q.(prof{ip}).K = Ks;
    for d = 1:2
        if d == 1, n = M.n; else, n = M.b0; end   % observed data, Asimov data
        v = zeros(size(sg)); z = [];
        for k = 1:numel(sg), [v(k), z] = poisson_profile(n, M.b0, M.A, Ks(:,k), z); end
        Q.(prof{ip}).q(d, :) = v - min(v);
    end
end
[lo, bo] = scan_limit(sg, Q.box.q(1,:)); le = scan_limit(sg, Q.box.q(2,:));
[lg, bg] = scan_limit(sg, Q.gauss.q(1,:)); lge = scan_limit(sg, Q.gauss.q(2,:));
check('Box: observed and expected bounds on sqrt(eps) (1e-4 fm)', [lo le]*1e4, [1.21 1.43], [0.01 0.01]);
check('Gaussian: observed and expected bounds (1e-4 fm)', [lg lge]*1e4, [0.94 1.11], [0.01 0.01]);
check('Grid point used for the pseudo-experiments (1e-4 fm)', sg(find(sg >= 1.209e-4, 1))*1e4, 1.2271, 1e-4);
check('Data compatible with zero width: -2 Delta ln L at sqrt(eps) = 0', [Q.box.q(1,1) Q.gauss.q(1,1)], [0 0], [0.01 0.01]);
k = find(sg >= 1.209e-4, 1);
fprintf('         (info) box at 1.21e-4 fm: deficit in the 1.9-3.5 TeV ee bins %.3f\n', mean(Q.box.K(M.fl == 1 & M.mb == 5, k)));
% subsets (box): electrons only, muons only, without the 1.9-3.5 TeV dielectron bins,
% without the empty bins above 3.5 TeV
Kb = Q.box.K; sel = {M.fl == 1, M.fl == 2, ~(M.fl == 1 & M.mb == 5), M.mb ~= 6};
lab = {'electrons only', 'muons only', 'without ee 1.9-3.5 TeV', 'without 3.5-10 TeV'};
ls = zeros(1, 4);
for i = 1:4
    s = sel{i}; A = nuisance_modes(M.V(s, s)); v = zeros(size(sg)); z = [];
    for k = 1:numel(sg), [v(k), z] = poisson_profile(M.n(s), M.b0(s), A, Kb(s,k), z); end
    ls(i) = scan_limit(sg, v - min(v));
    if i == 2, q0mu = v(1) - min(v); end
end
check('Box subsets: e only, mu only, without ee 1.9-3.5, without 3.5-10 TeV (1e-4 fm)', ls*1e4, [1.08 1.86 1.64 1.14], 0.02);
check('Muons only: -2 Delta ln L at zero width', q0mu, 0.9, 0.05);
% robustness of the box bound (review of 18 Dec 2026): covariance scaled by four,
% Drell-Yan share scaled by 0.9 and 1.1, u/d luminosity ratio 1.5 and 4, the two top
% mass bins merged in each group, and the ADD selection (masses from 1.8 TeV)
Fb = fw_form_factor_table('box'); var_lab = {}; var_lim = [];
vs = {{4, 2.5, 1}, {1, 2.5, 0.9}, {1, 2.5, 1.1}, {1, 1.5, 1}, {1, 4, 1}};
for iv = 1:numel(vs)
    a = vs{iv}; A4 = nuisance_modes(a{1}*M.V); v = zeros(size(sg)); z = [];
    for k = 1:numel(sg), [v(k), z] = poisson_profile(M.n, M.b0, A4, M.K(sg(k), Fb, a{2}, a{3}), z); end
    var_lim(end+1) = scan_limit(sg, v - min(v)); %#ok<SAGROW>
end
key = [M.cs M.fl M.yr M.eta min(M.mb, 5)]; [~, ~, grp] = unique(key, 'rows');
G = sparse(grp, 1:numel(M.n), 1); G = full(G); v = zeros(size(sg)); z = [];
for k = 1:numel(sg), [v(k), z] = poisson_profile_grouped(M.n, M.b0, M.A, Q.box.K(:,k), G, z); end
var_lim(end+1) = scan_limit(sg, v - min(v));
MA = cms_model('add'); v = zeros(size(sg)); ve = v; z = []; ze = [];
for k = 1:numel(sg)
    KA = MA.K(sg(k), Fb);
    [v(k), z] = poisson_profile(MA.n, MA.b0, MA.A, KA, z); [ve(k), ze] = poisson_profile(MA.b0, MA.b0, MA.A, KA, ze);
end
var_lim(end+1) = scan_limit(sg, v - min(v));
check('Box, covariance x 4 / Drell-Yan share x 0.9 / x 1.1 (1e-4 fm)', var_lim(1:3)*1e4, [1.24 1.25 1.17], 0.01);
check('Box, u/d luminosity ratio 1.5 / 4 (1e-4 fm)', var_lim(4:5)*1e4, [1.23 1.20], 0.01);
check('Box, two top mass bins merged in each group: 120 groups, bound (1e-4 fm)', [size(G, 1) var_lim(6)*1e4], [120 1.14], [0 0.01]);
check('Box, ADD selection (83 events, 120 bins): observed and expected (1e-4 fm)', [sum(MA.n) var_lim(7)*1e4 scan_limit(sg, ve - min(ve))*1e4], [83 1.05 1.48], [0 0.01 0.01]);
if exist('s19_ntoys', 'var') && s19_ntoys > 0
    if exist('s19_seed', 'var'), rand('seed', s19_seed); randn('seed', 100 + s19_seed); else, rand('seed', 19); randn('seed', 119); end %#ok<RAND>
    kb = find(sg >= 1.209e-4, 1); Kb = Q.box.K(:, kb); qt = zeros(1, s19_ntoys);
    fprintf('         (info) pseudo-experiments generated at the grid point %.4e fm\n', sg(kb));
    for t = 1:s19_ntoys
        c = randn(size(M.A, 2), 1);                   % auxiliary measurements, true z = 0
        n = poisson_draw(M.b0.*Kb); v = zeros(1, kb); z = c;
        for k = kb:-1:1, [v(k), z] = poisson_profile(n, M.b0, M.A, Q.box.K(:,k), z, c); end
        qt(t) = v(kb) - min(v);
    end
    pf = mean(qt > 2.71); qs = sort(qt); local_q95 = qs(ceil(0.95*numel(qs)));
    check(sprintf('Pseudo-experiments at the bound (%d): P(q > 2.71) below 5%%', s19_ntoys), pf < 0.05, 1, 0);
    fprintf('         (info) P(q > 2.71) = %.4f +- %.4f; 5%% point of q = %.2f\n', pf, sqrt(pf*(1 - pf)/s19_ntoys), local_q95);
end
