%S16_KERNEL_SPLIT_NEAR_ZONE  Section 2.16: instantaneous and transverse parts of the
%   Fokker kernel, and the near-zone corrections (Lean: DirectAction/Kernel.lean).
fprintf('\n== S16  Coulomb and transverse parts of the Fokker kernel; near zone (Section 2.16) ==\n');
rand('seed', 16); randn('seed', 16); %#ok<RAND>
% Fourier split: (rho1 rho2 - J1.J2)/(k^2 - w^2) = rho1 rho2/k^2 - J1T.J2T/(k^2 - w^2),
% for currents that conserve charge, w rho = k.J
res = zeros(1, 1000);
for t = 1:1000
    k = randn(3,1); w = 3*randn; J1 = randn(3,1); J2 = randn(3,1);
    if abs(w) < 1e-3 || abs(k'*k - w^2) < 1e-2, w = w + 0.5; end
    r1 = (k'*J1)/w; r2 = (k'*J2)/w; K = k'*k;
    J1T = J1 - (k'*J1)/K*k; J2T = J2 - (k'*J2)/K*k;
    lhs = (r1*r2 - J1'*J2)/(K - w^2);
    rhs = r1*r2/K - (J1T'*J2T)/(K - w^2);
    res(t) = abs(lhs - rhs)/max(1, abs(lhs));
end
check('Fourier split, 1000 random conserved currents: max residual', max(res), 0, 1e-12);
check('Transverse current is orthogonal to k (max |k.J_T|)', abs(k'*J1T), 0, 1e-13);
% time domain: outside the cone (0 < tau < r) the longitudinal part W = tau/(4 pi r)
r = 2; tau = [0.5 1 1.5 2.5 3];
W = (tau.*(tau > 0) - (tau - r).*(tau > r))/(4*pi*r);
check('W = tau/(4 pi r) before the light arrives, r/(4 pi r) after', W, [tau(1:3) r r]/(4*pi*r), 1e-15);
% near zone, x = kr
x = 0.1;
check('Received power |1 - i kr|^2 - 1 at kr = 0.1 (1%)', abs(1 - 1i*x)^2 - 1, 0.01, 1e-15);
check('Received power perpendicular to the dipole |1 - i kr - (kr)^2|^2 - 1 = -(kr)^2 + (kr)^4 at kr = 0.1', abs(1 - 1i*x - x^2)^2 - 1, -0.0099, 1e-15);
check('Field amplitude sqrt(1 + (kr)^2) - 1 at kr = 0.1 vs (kr)^2/2', sqrt(1 + x^2) - 1, 0.005, 2e-5);
check('Phase lag kr - atan(kr) at kr = 0.1 vs (kr)^3/3', x - atan(x), x^3/3, 3e-6);
xs = logspace(-3, 1, 400);
check('0 <= kr - atan(kr) <= (kr)^3/3 for 1e-3 <= kr <= 10', ...
      [all(xs - atan(xs) >= 0) all(xs - atan(xs) <= xs.^3/3 + 1e-16)], [1 1], 0);
