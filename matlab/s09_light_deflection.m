%S09_LIGHT_DEFLECTION  Section 2.12, Table 5.11: ray tracing through n(r) = 1 + (1+gamma) GM/(c^2 r).
fprintf('\n== S09  Light deflection in the effective medium (Section 2.12, Table 5.11) ==\n');
P = params();
Rsun = 6.957e8;
m = P.GMsun/P.c^2/Rsun;                 % GM/(c^2 b) with b = solar radius
rad2arcsec = 180/pi*3600;
gam = [-1 0 1]; out = zeros(1, 3);
L = 2e4;                                % integrate from x = -L to +L (units of b)
for j = 1:3
    nfun = @(x, y) 1 + (1 + gam(j))*m./sqrt(x.^2 + y.^2);
    % ray equation d/ds(n dr/ds) = grad n, written with x as the parameter
    f = @(x, s) [s(2); (1 + s(2)^2)*(dny(x, s(1), m, gam(j)) - s(2)*dnx(x, s(1), m, gam(j)))/nfun(x, s(1))];
    opt = odeset('RelTol', 1e-12, 'AbsTol', 1e-20);
    [~, S] = ode45(f, [-L 0 L], [1; 0], opt);
    slope = S(end, 2);
    tail = 2*(1 + gam(j))*m*(1 - L/sqrt(L^2 + 1));   % deflection beyond |x| > L (first order)
    out(j) = (abs(atan(slope)) + tail)*rad2arcsec;
end
formula = (1 + gam)/2*4*m*rad2arcsec;
check('Deflection for gamma = -1, 0, 1 equals (1+gamma)/2 x 4GM/(c^2 b)', out, formula, 5e-4);
check('Table 5.11 values (arcsec)', out, [0 0.8758 1.7515], 2e-3);
check('Conformal factor only (gamma = -1): no deflection', out(1), 0, 1e-12);
