%S20_LHC_DILEPTON_ATLAS  Section 2.17: the ATLAS lepton-pair spectra (EXOT-2019-16,
%   139 fb^-1, 13 TeV; counts from HEPData ins1802523) against their simulated
%   background, read from the vector graphics of auxiliary figures 5a (ee) and 6a
%   (mumu); alone and combined with the CMS fit of s19.
fprintf('\n== S20  ATLAS spectra against simulated background; combination with CMS (Section 2.17) ==\n');
here = fileparts(mfilename('fullpath'));
T = dlmread(fullfile(here, '..', 'data', 'atlas_spectra_simulated_background.csv'), ',', 1, 0);
fl = T(:,1); lo = T(:,2); hi = T(:,3); n = T(:,4); b = T(:,5); fd = T(:,6);
ee = fl == 1;
check('Simulated background summed over the signal regions: ee >= 2.2 TeV, mumu >= 2.07 TeV', ...
      [sum(b(ee & lo >= 2199)) sum(b(~ee & lo >= 2069))], [14.5 10.1], [0.05 0.05]);
check('Data in the signal regions (published: 19 and 6, mumu region starts inside a bin)', ...
      [sum(n(ee & lo >= 2199)) sum(n(~ee & lo >= 2052))], [19 6], 0);
s = ee & lo >= 1890 & hi <= 3605; u = ~ee & lo >= 1890 & hi <= 3605;
check('1.9-3.5 TeV: data and simulation, ee then mumu', [sum(n(s)) sum(b(s)) sum(n(u)) sum(b(u))], [30 34.5 11 18.9], [0 0.1 0 0.1]);
% likelihood: 5% normalization and a shape term growing with log mass to 14% (ee) and
% 24% (mumu) at 2.5 TeV, one pair of nuisances per flavour
mc = sqrt(lo.*hi); shp = max(log(mc/400)/log(2500/400), 0).*(0.14*ee + 0.24*~ee);
mu = @(z, K) max(b.*(1 + 0.05*(z(1)*ee + z(2)*~ee)).*(1 + shp.*(z(3)*ee + z(4)*~ee)), 1e-9).*K;
nllA = @(z, K, nn) 2*sum(mu(z, K) - nn.*log(mu(z, K))) + z(:)'*z(:);
hbarc = 0.1973269804; Ff = fw_form_factor_table('box');
sg = [0 logspace(log10(5e-6), log10(4e-4), 90)];
KA = zeros(numel(n), numel(sg));
for k = 1:numel(sg)
    for i = 1:numel(n)
        m = linspace(lo(i), hi(i), 8);
        KA(i,k) = 1 + fd(i)*(mean(dy_ratio(m, Ff(sg(k)*m/hbarc))) - 1);
    end
end
opt = optimset('TolX', 1e-9, 'TolFun', 1e-11, 'MaxFunEvals', 20000, 'MaxIter', 20000, 'Display', 'off');
vA = zeros(2, numel(sg));
for d = 1:2
    if d == 1, nn = n; else, nn = b; end
    z = zeros(4, 1);
    for k = 1:numel(sg)
        [z, vA(d,k)] = fminsearch(@(zz) nllA(zz, KA(:,k), nn), z, opt);
    end
end
qA = vA(1,:) - min(vA(1,:)); [lA, bA] = scan_limit(sg, qA); lAe = scan_limit(sg, vA(2,:) - min(vA(2,:)));
check('ATLAS alone: best fit, -2 Delta ln L at zero width', [bA*1e4 qA(1)], [1.57 2.38], [0.05 0.05]);
check('ATLAS alone: observed and expected bounds (1e-4 fm)', [lA lAe]*1e4, [2.08 1.50], [0.02 0.02]);
% reductions predicted at sqrt(eps) = 1.6e-4 fm (best fit rounded) between 1.9 and 3.5 TeV,
% of the Drell-Yan component and of the total simulated background (Section 2.17)
r16 = zeros(numel(n), 1);
for i = 1:numel(n), m = linspace(lo(i), hi(i), 8); r16(i) = mean(dy_ratio(m, Ff(1.6e-4*m/hbarc))); end
red = zeros(1, 4); win = {s, u};
for c = 1:2
    w = win{c}; dyw = b(w).*fd(w);
    red(c) = 1 - sum(dyw.*r16(w))/sum(dyw); red(c + 2) = sum(dyw.*(1 - r16(w)))/sum(b(w));
end
check('ATLAS, 1.6e-4 fm, 1.9-3.5 TeV: reduction of DY (ee, mumu) and of total (ee, mumu), %', 100*red, [26.6 27.0 18.6 24.1], 0.06);
% combination with CMS (independent nuisances: the profiles add)
M = cms_model(); Fc = fw_form_factor_table('box'); vC = zeros(2, numel(sg));
for d = 1:2
    if d == 1, nc = M.n; else, nc = M.b0; end
    z = [];
    for k = 1:numel(sg), [vC(d,k), z] = poisson_profile(nc, M.b0, M.A, M.K(sg(k), Fc), z); end
end
v = vC(1,:) + vA(1,:); qC = v - min(v); lC = scan_limit(sg, qC);
ve = vC(2,:) + vA(2,:); lCe = scan_limit(sg, ve - min(ve));
check('CMS + ATLAS: -2 Delta ln L at zero width', qC(1), 0.09, 0.03);
check('CMS + ATLAS: observed and expected bounds (1e-4 fm)', [lC lCe]*1e4, [1.36 1.29], [0.02 0.02]);
