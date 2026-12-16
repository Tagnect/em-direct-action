%S07_PREMETRIC_LORENTZ  Sections 2.9-2.10, Tables 5.5, 5.7-5.9: Fresnel quartic, kernel, Lorentz, Fizeau.
fprintf('\n== S07  Fresnel quartic, direct-interaction kernel, Lorentz and Fizeau (Sections 2.9-2.10) ==\n');
rng(2);
I3 = eye(3); err = zeros(1, 5);
for trial = 1:50
    k = randn(3,1); w = randn; A = k.'*k; x = k(1); y = k(2); z = k(3);
    W = @(eps, mu) det(wave_matrix(w, k, eps, mu))/w^2;
    err(1) = max(err(1), abs(W(I3, I3) - (w^2 - A)^2));
    lam = 1.7;
    err(2) = max(err(2), abs(W(lam*I3, I3/lam) - lam^3*(w^2 - A)^2)/lam^3);
    err(3) = max(err(3), abs(W(diag([2 2 3]), I3) - (2*w^2 - A)*(6*w^2 - 2*x^2 - 2*y^2 - 3*z^2)));
    B = 2*x^2 + 3*y^2 + 5*z^2;
    err(4) = max(err(4), abs(W(diag([2 3 5]), I3) - (30*w^4 - (16*x^2 + 21*y^2 + 25*z^2)*w^2 + A*B)));
    err(5) = max(err(5), abs(W(diag([2 2 3]), diag([2 2 3])) - 12*(w^2 - (x^2 + y^2)/6 - z^2/4)^2));
end
check('Table 5.7: W for eps = mu = 1 is (w^2 - k^2)^2', err(1), 0, 1e-9);
check('Table 5.7: W for eps = lambda, mu = 1/lambda is lambda^3 (w^2 - k^2)^2', err(2), 0, 1e-9);
check('Table 5.7: uniaxial eps = diag(2,2,3) factorizes into two cones', err(3), 0, 1e-9);
check('Biaxial eps = diag(2,3,5): W = 30w^4 - (16x^2+21y^2+25z^2)w^2 + A B', err(4), 0, 1e-8);
check('Section P2: eps = mu = diag(2,2,3) gives W = 12(w^2 - (x^2+y^2)/6 - z^2/4)^2', err(5), 0, 1e-8);
% a factorization (A + c w^2)(B + d w^2) would need d + c eps_i = -(16, 21, 25): inconsistent
cd = [1 2; 1 3]\[-16; -21];
check('Biaxial: (d,c) from the first two equations leave the third off by -6', cd(1) + 5*cd(2) + 25, -6, 1e-12);
% no real waves for eps = -1 (Euclidean vacuum): W = (k^2 + w^2)^2 > 0
k = randn(3,1);
check('Table 5.9: eps = -1 gives W = -(k^2 + w^2)^2 < 0, no real wave', det(wave_matrix(0.7, k, -I3, I3))/0.49, -(k.'*k + 0.49)^2, 1e-9);

% Direct-interaction kernel J_a.D.J_b, D = (M + tau tau')^{-1}, on conserved currents
eta = diag([1 -1 -1 -1]);
gaugeSpread = 0; scaleErr = 0; ratio = [];
for trial = 1:20
    k = randn(3,1); w = 2*randn;
    [~, M] = wave_matrix(w, k, I3, I3);
    Ja = M*randn(4,1); Jb = M*randn(4,1);            % conserved: in the image of M
    vals = zeros(1, 4);
    for g = 1:4
        tau = randn(4,1); vals(g) = Ja.'*((M + tau*tau.')\Jb);
    end
    gaugeSpread = max(gaugeSpread, (max(vals) - min(vals))/abs(mean(vals)));
    [~, M2] = wave_matrix(2*w, 2*k, I3, I3); tau = randn(4,1);
    scaleErr = max(scaleErr, abs((Ja.'*((M2 + tau*tau.')\Jb))/vals(1) - 0.25));
    kk = w^2 - k.'*k;
    ratio(end+1) = vals(1)/(-(Ja.'*eta*Jb)/kk); %#ok<SAGROW>
end
check('Table 5.5: J.D.J independent of the gauge (relative spread)', gaugeSpread, 0, 1e-6);
check('Table 5.5: J.D(2k).J / J.D(k).J (conserved currents)', 0.25 + scaleErr, 0.25, 1e-9);
check('Table 5.5: kernel / (-Ja.Jb / k_mu k^mu), isotropic vacuum', [min(ratio) max(ratio)], [1 1], 1e-6);
% static limit: Coulomb repulsion between like charges
k = randn(3,1); [~, M] = wave_matrix(0, k, I3, I3); tau = randn(4,1);
Ja = [1.3; 0; 0; 0]; Jb = [0.8; 0; 0; 0];
check('Static limit: J.D.J = rho_a rho_b/|k|^2', Ja.'*((M + tau*tau.')\Jb), 1.3*0.8/(k.'*k), 1e-10);
% dimension of the kernel of M on shell
k = randn(3,1); w = norm(k); [~, M] = wave_matrix(w, k, I3, I3);
s = svd(M); check('Isotropic, on shell: dim ker M = 3 (gauge + 2 polarizations)', sum(s < 1e-10*s(1)), 3, 0);
k = [0.3; -0.4; 0.5]; epsU = diag([2 2 3]);
w = sqrt((2*k(1)^2 + 2*k(2)^2 + 3*k(3)^2)/6);       % extraordinary sheet
[~, M] = wave_matrix(w, k, epsU, I3); s = svd(M);
check('Uniaxial, simple sheet: dim ker M = 2', sum(s < 1e-10*s(1)), 2, 0);
k = [0; 0; 0.7]; w = 0.7/sqrt(2); [~, M] = wave_matrix(w, k, epsU, I3); s = svd(M);
check('Uniaxial, optic axis (sheets meet): dim ker M = 3', sum(s < 1e-10*s(1)), 3, 0);

% Lorentz boost: W(Lambda k)/W(k) = 1 in the isotropic vacuum
b = 0.6; gm = 1/sqrt(1 - b^2); maxdev = 0;
for trial = 1:3
    k = randn(3,1); w = randn;
    w2 = gm*(w - b*k(1)); k2 = k; k2(1) = gm*(k(1) - b*w);
    maxdev = max(maxdev, abs((w2^2 - k2.'*k2)^2/(w^2 - k.'*k)^2 - 1));
end
check('Table 5.8: W(Lambda k)/W(k), beta = 0.6, isotropic', 1 + maxdev, 1, 1e-12);
% Fizeau: water (n = 1.333) at rest in its frame, Gordon form of the cone,
% roots of W in the laboratory for k along the motion
n = 1.333; vs = [0 0.1 0.3 0.6]; u = zeros(size(vs));
for j = 1:numel(vs)
    v = vs(j); g = 1/sqrt(1 - v^2); U = g*[1 v 0 0];        % medium 4-velocity
    G = diag([1 -1 -1 -1]) + (n^2 - 1)*(U.'*U);              % optical metric, contravariant
    % G^{mu nu} k_mu k_nu = 0 with k_mu = (w, -k, 0, 0), k = 1
    c2 = G(1,1); c1 = -2*G(1,2); c0 = G(2,2);
    rt = roots([c2 c1 c0]); u(j) = max(rt(rt > 0));
end
check('Table 5.8: phase velocity in moving water, v = 0, 0.1, 0.3, 0.6', u, [0.75018755 0.79085834 0.85725658 0.93109157], 2e-8);
check('Relativistic addition (c/n + v)/(1 + v/(n c))', u, (1/n + vs)./(1 + vs/n), 1e-12);
v = 1e-3; g = 1/sqrt(1 - v^2); U = g*[1 v 0 0]; G = diag([1 -1 -1 -1]) + (n^2 - 1)*(U.'*U);
rt = roots([G(1,1) -2*G(1,2) G(2,2)]); drag = (max(rt) - 1/n)/v;
check('Drag coefficient (small v) and Fresnel 1 - 1/n^2', [drag 1 - 1/n^2], [0.4372 0.4372], 6e-4);
