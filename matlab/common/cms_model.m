function M = cms_model(selection)
%CMS_MODEL  Inputs of the fit to the CMS lepton-pair spectra (Section 2.17).
%   CMS-EXO-19-019, HEPData record ins1849964 (13 TeV; 137 fb^-1 ee, 140 fb^-1 mumu):
%   144 bins of the contact-interaction analysis with the background covariance,
%   the background mass spectrum (weights inside each bin) and the Drell-Yan share.
%   selection: 'ci' (default; tables 37 and 39, masses from 400 GeV) or 'add' (tables 38
%   and 40, masses from 1.8 TeV). M.n, M.b0, M.A (nuisance modes),
%   M.K(sqrt_eps_fm, F, ru, fdy_scale) (signal factor per bin; ru = u/d luminosity
%   ratio, default 2.5; fdy_scale multiplies the Drell-Yan share, default 1).
here = fileparts(mfilename('fullpath')); D = fullfile(here, '..', '..', 'data');
if nargin < 1, selection = 'ci'; end
B = dlmread(fullfile(D, ['cms_' selection '_bins.csv']), ',', 1, 0);
M.n = B(:,1); M.b0 = B(:,2); M.fl = B(:,3); M.yr = B(:,4); M.cs = B(:,5); M.eta = B(:,6); M.mb = B(:,7);
V = dlmread(fullfile(D, ['cms_' selection '_covariance.csv']), ',', 0, 0); V = (V + V')/2;
M.V = V; [M.A, M.nkeep, M.nneg] = nuisance_modes(V);
S = dlmread(fullfile(D, 'cms_mass_spectrum.csv'), ',', 1, 0);
Y = dlmread(fullfile(D, 'cms_drell_yan_share.csv'), ',', 1, 0);
if strcmp(selection, 'ci'), M.edges = [400 500 700 1100 1900 3500 10000];
else, M.edges = [1800 2200 2600 3000 3400 10000]; end
nb = numel(M.edges) - 1;
hbarc = 0.1973269804;
for fl = 1:2
    s = S(S(:,1) == fl, :); ok = s(:,3) > 0; lx = log(s(ok,2)); ly = log(s(ok,3));
    hi = s(ok,2) > 2000; p = polyfit(lx(hi), ly(hi), 1);
    M.dens{fl} = @(m) local_dens(m, lx, ly, p(1));
    y = Y(Y(:,1) == fl, :); c = sqrt(y(:,2).*min(y(:,3), 4000)); fr = y(:,5)./y(:,4);
    M.fdy{fl} = @(m) interp1(log(c), fr, min(max(log(m), log(c(1))), log(c(end))));
end
M.nb = nb; M.K = @(se, Ff, varargin) local_K(M, se, Ff, hbarc, varargin{:});
end

function d = local_dens(m, lx, ly, slope)
x = log(m); d = exp(interp1(lx, ly, min(max(x, lx(1)), lx(end))));
hi = x > lx(end); d(hi) = exp(ly(end) + slope*(x(hi) - lx(end)));
end

function K = local_K(M, se, Ff, hbarc, ru, fs)
if nargin < 5, ru = 2.5; end
if nargin < 6, fs = 1; end
T = zeros(2, M.nb);
for fl = 1:2
    for k = 1:M.nb
        m = logspace(log10(M.edges(k)), log10(M.edges(k+1)), 300); w = M.dens{fl}(m).*m;
        R = dy_ratio(m, Ff(se*m/hbarc), ru); f = fs*M.fdy{fl}(m);
        T(fl, k) = trapz(log(m), w.*(1 + f.*(R - 1)))/trapz(log(m), w);
    end
end
K = T(sub2ind(size(T), M.fl, M.mb));
end
