%S15_CHARGE_SHEETS  Section 2.12, Table 5.18: retarded sums with charge sheets, convergence.
fprintf('\n== S15  Charge sheets: time refraction by direct action (Section 2.12, Table 5.18) ==\n');
hs = [1 0.5 0.25];
Us = zeros(1, 3); Ug3 = Us; Ug6 = Us; rs = Us; rg = Us;
for j = 1:3
    o = charge_sheets(hs(j), 0, 700, [500 1000]);
    Us(j) = o(2,1)/o(1,1); Ws = (o(2,2) - o(1,2))/o(1,1); rs(j) = Us(j) - 1 - Ws;
    if j == 1, W1s = Ws; end
    o = charge_sheets(hs(j), 150, 1000, [550 1300 1600]);
    Ug3(j) = o(2,1)/o(1,1); Ug6(j) = o(3,1)/o(1,1);
    Wg3 = (o(2,2) - o(1,2))/o(1,1); Wg6 = (o(3,2) - o(1,2))/o(1,1);
    rg(j) = Ug6(j) - 1 - Wg6;
    if j == 1, W1g3 = Wg3; W1g6 = Wg6; rg3 = Ug3(1) - 1 - Wg3; end
    fprintf('         (info) h = %.2f: sudden %.7f, gradual (+300) %.7f, gradual (+600) %.7f\n', hs(j), Us(j), Ug3(j), Ug6(j));
end
check('Step 1, sudden switch: U_after/U_before, work, balance', [Us(1) W1s rs(1)], [0.9516 -0.0481 -3e-4], [5e-5 5e-5 5e-5]);
check('Step 1, gradual, read 300 after: U, work, balance', [Ug3(1) W1g3 rg3], [0.8891 -0.1107 -2e-4], [5e-5 5e-5 5e-5]);
check('Step 1, gradual, read 600 after: U, work', [Ug6(1) W1g6], [0.8889 -0.1109], [5e-5 5e-5]);
check('Gradual: residual falls by ~4 when the step is halved', [rg(1)/rg(2) rg(2)/rg(3)], [3.98 3.98], [0.02 0.02]);
% extrapolation to zero step: U(h) = U0 + c1 h + c2 h^2 through the three steps
V = [ones(3,1) hs(:) hs(:).^2];
cs = V\Us(:); cg = V\Ug6(:);
check('Extrapolated sudden switch vs probe packet with entrance transmission', cs(1), 0.951649, 1e-5);
check('Extrapolated gradual switch (read 600 after) vs probe packet', cg(1), 0.888576, 3e-6);
% literal retarded double sum equals the O(N) recursion (small grid)
Nn = 120; m0 = 40; ns = 220; w1 = 2*pi/40;
src = @(n) sin(w1*n).*exp(-((n - 60)/20).^2);
wp2f = @(n) 0.06^2*(n < 150) + 0.10^2*(n >= 150);
hist = zeros(ns + 1, Nn); K = zeros(1, Nn); E = K; Ea = zeros(ns, Nn);
R = K; L = K; Eb = Ea; Kb = K; Ebb = K;
med = (0:Nn-1) >= m0; idx = abs((0:Nn-1)' - (0:Nn-1));
for n = 1:ns
    K(med) = K(med) + wp2f(n)*E(med); K(1) = src(n);
    hist(n + 1, :) = K;
    tt = n - idx; okk = tt >= 1;
    Hn = zeros(Nn); lin = sub2ind(size(hist), max(tt, 0) + 1, repmat(1:Nn, Nn, 1));
    Hn(okk) = hist(lin(okk)); E = -0.5*sum(Hn, 2)'; Ea(n, :) = E;
    Kb(med) = Kb(med) + wp2f(n)*Ebb(med); Kb(1) = src(n);
    R = [0, R(1:end-1)] + Kb; L = [L(2:end), 0] + Kb; Ebb = -0.5*(R + L - Kb); Eb(n, :) = Ebb;
end
check('Literal retarded sum versus recursion (max difference)', max(abs(Ea(:) - Eb(:))), 0, 1e-12);
