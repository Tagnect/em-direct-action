%S18_OPACITY_WEIGHT  Section 2.18: weight of the material absorber in terms of the
%   optical depths of future and past (Lean: DirectAction/Opacity.lean).
%   Identities for the weight, and the values of Section 2.18 recomputed from the
%   tabulated optical depths (data/cosmic_opacity_P4.csv); the program that computed
%   the depths is not part of this repository.
fprintf('\n== S18  Weight of the material absorber and optical depths (Section 2.18) ==\n');
rand('seed', 18); %#ok<RAND>
w = @(f, p) (f - p)./(2 - f - p);
tf = 10*rand(1, 2000); tp = 10*rand(1, 2000);
f = 1 - exp(-tf); p = 1 - exp(-tp);
check('w = (f - p)/(2 - f - p) = tanh((tau_f - tau_p)/2), 2000 random pairs', max(abs(w(f, p) - tanh((tf - tp)/2))), 0, 1e-12);
tf = 40*rand(1, 2000); tp = 40*rand(1, 2000);
ww = (exp(-tp) - exp(-tf))./(exp(-tf) + exp(-tp));   % same w, written without cancellation
check('w < 1 for finite depths: 1 - w = 2 e^-tau_f/(e^-tau_f + e^-tau_p) > 0', all(2*exp(-tf)./(exp(-tf) + exp(-tp)) > 0), 1, 0);
check('w <= 0 exactly when tau_f <= tau_p', all((ww <= 0) == (tf <= tp)), 1, 0);
check('Transparent past (tau_p = 0): w = f/(2 - f) -> 1 only as tau_f -> inf', w(1 - exp(-[1 5 20]), 0), tanh([1 5 20]/2), 1e-15);
check('Escaping fraction e^-tau falls with depth', all(diff(exp(-linspace(0, 50, 101))) < 0), 1, 0);
% Section 2.18: optical depths of the real universe at 261 frequencies (10 kHz to
% 10 PeV and beyond), tabulated by process in ../data/cosmic_opacity_P4.csv. The program
% that computed the depths is not included; these checks recompute the totals, the
% weights and the values quoted in the manuscript from the table.
here = fileparts(mfilename('fullpath'));
T = dlmread(fullfile(here, '..', 'data', 'cosmic_opacity_P4.csv'), ',', 1, 0);
nu = T(:,1); E = T(:,2); tfA = T(:,11); tfB = T(:,12); tp = T(:,25:27); W = T(:,30:35);
check('Opacity table: 261 frequencies from 10 kHz', [numel(nu) nu(1)], [261 1e4], 0);
check('Future totals = free-free + photoionization + pairs (CMB, EBL) + Bethe-Heitler (A and B)', ...
      max(abs([sum(T(:,[3 5 7 8 9]), 2) - tfA; sum(T(:,[4 6 7 8 9]), 2) - tfB]./[tfA; tfB])), 0, 1e-12);
check('Past totals = sum of the four processes (cuts z = 1100, 1e4, 1e6)', ...
      max(max(abs((T(:,13:15) + T(:,16:18) + T(:,19:21) + T(:,22:24) - tp)./tp))), 0, 1e-12);
Wc = [tanh((tfA - tp)/2) tanh((tfB - tp)/2)];
check('Tabulated w = tanh[(tau_f - tau_p)/2], six scenarios', max(abs(Wc(:) - W(:))), 0, 1e-11);
WA = W(:,1:3); check('Scenario A (today''s ionization): w <= 0 at all frequencies, three cuts', all(WA(:) <= 0), 1, 0);
pB = W(:,4) > 0; pB4 = W(:,5) > 0;
check('Scenario B, cut 1100: largest w and range with w > 0 (eV)', [max(W(:,4)) min(E(pB)) max(E(pB))], [0.586 99.2 3302], [5e-4 0.1 1]);
check('Scenario B, cut 1e4: largest w and upper end of w > 0 (eV); cut 1e6: none positive', [max(W(:,5)) max(E(pB4)) any(W(:,6) > 0)], [0.586 403.2 0], [5e-4 0.1 0]);
li = @(c, e) exp(interp1(log(E), log(c), log(e)));
check('Future depth (A): 10 kHz, 1.1 TeV, 2 PeV', [tfA(1) li(tfA, 1.1e12) li(tfA, 2e15)], [4.55 2.58 1.73e5], [0.01 0.01 0.01e5]);
hi = find(E > 1e9); k = hi(find(tfA(hi(1:end-1)) < 1 & tfA(hi(2:end)) >= 1, 1));
check('Future depth (A) passes 1 between 0.43 and 0.55 TeV (grid points)', [E(k) E(k+1)]/1e12, [0.433 0.547], 1e-3);
[~, i10] = min(abs(log(nu/1e10)));
vis = E > 1.6 & E < 3.3;
check('Future depth (A) at 9.7 GHz and largest in the visible', [nu(i10)/1e9 tfA(i10) max(tfA(vis))], [9.71 1.48e-12 2.49e-23], [0.01 0.01e-12 0.01e-23]);
eu = find(E > 10 & E < 100); [tmax, im] = max(tfB(eu));
check('Scenario B: extreme-ultraviolet peak of the future depth (value, eV)', [tmax E(eu(im))], [19.3 24.4], [0.05 0.05]);
ok = tp(:,3) < 1;
check('Past cut at z = 1e6: transparent band (GHz)', [min(nu(ok)) max(nu(ok))]/1e9, [1.497 1658.0], [1e-3 0.1]);
wmw = @(f) interp1(log(nu), W(:,3), log(f));
check('Microwave window, cut 1e6: w at 1.9, 9.7, 20 and 100 GHz', [W(nu > 1.8e9 & nu < 2e9, 3) W(i10, 3) wmw(2e10) wmw(1e11)], [-0.194 -0.00527 -1.04e-3 -1.8e-5], [5e-4 5e-5 0.03e-3 0.05e-5]);
