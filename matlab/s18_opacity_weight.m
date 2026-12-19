%S18_OPACITY_WEIGHT  Section 2.18: weight of the material absorber in terms of the
%   optical depths of future and past (Lean: DirectAction/Opacity.lean).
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
