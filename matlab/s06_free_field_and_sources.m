%S06_FREE_FIELD_AND_SOURCES  Section 2.8, Table 5.6: free field R, conditions of P4 on sources.
fprintf('\n== S06  Free field R and nonradiating sources (Section 2.8, Table 5.6) ==\n');
% R = (1/2)(F_ret - F_adv) of an isolated emitter, theta = 90 deg, sigma = 1:
% r R(r,t) = [g(t - r) - g(t + r)]/2 with g(u) = exp(-u^2/2)
g = @(u) exp(-u.^2/2);
tlist = [-60 -20 20 60 100];
for k = 1:numel(tlist)
    t = tlist(k); r = linspace(0.01, abs(t) + 40, 400001);
    rR = (g(t - r) - g(t + r))/2;
    R = rR./r;
    shell = abs(r - abs(t)) < 8;
    Eshell = trapz(r(shell), rR(shell).^2);
    out = max(abs(R(r > abs(t) + 8)));
    check(sprintf('t = %4d: max|R|, max|rR|, shell energy', t), [max(abs(R)) max(abs(rR)) Eshell], ...
          [0.5/abs(t) 0.5 0.4431], [3e-4 1.5e-3 1e-4]);
    check(sprintf('t = %4d: |R| beyond |t| + 8 sigma below 1e-15', t), out < 1e-15, 1, 0);
end
% Two opposite pulses separated by d leave the relative amplitude 2|sin(k d/2)|
h = @(t) sin(pi*t).^4;
for kk = [1 1.5 2]
    A = integral(@(t) h(t).*exp(1i*kk*t), 0, 1, 'AbsTol', 1e-14);
    B = integral(@(t) h(t).*exp(1i*kk*(t + 2*pi)), 0, 1, 'AbsTol', 1e-14);
    check(sprintf('Two pulses, k = %.1f: |A - B|/|A| = 2|sin(k pi)|', kk), abs(A - B)/abs(A), 2*abs(sin(kk*pi)), 1e-12);
end
% A source S = h'' + k^2 h (a d'Alembertian of a compact g) is nonradiating on shell
h6 = @(t) sin(pi*t).^6;
d2 = @(t) 6*pi^2*(5*sin(pi*t).^4.*cos(pi*t).^2 - sin(pi*t).^6);
ks = linspace(0.1, 15, 150); m1 = 0; m2 = 0;
for kk = ks
    m1 = max(m1, abs(integral(@(t) (d2(t) + kk^2*h6(t)).*exp(1i*kk*t), 0, 1, 'AbsTol', 1e-11, 'RelTol', 1e-10)));
end
check('S = h'''' + k^2 h: max |int S e^{ik eta}| over 150 modes', m1, 0, 1e-10);
check('Fixed-profile pulse h: |int h e^{i eta}| at k = 1 (nonzero)', abs(integral(@(t) h6(t).*exp(1i*t), 0, 1)), 0.3103, 1e-4);
% Two-shell example: flux through any sphere in the vacuum gap
f   = @(u) (abs(u) < 1).*(1 - u.^2).^6;
fp  = @(u) (abs(u) < 1).*(-12*u.*(1 - u.^2).^5);
fpp = @(u) (abs(u) < 1).*(-12*(1 - u.^2).^5 + 120*u.^2.*(1 - u.^2).^4);
target = 8*pi/3*integral(@(u) fpp(u).^2, -1, 1, 'AbsTol', 1e-12, 'RelTol', 1e-13);
check('Two shells: (8 pi/3) int |f''''|^2 du', target, 543.39034, 5e-5);
check('Two shells: closed form 167772160 pi/969969', target, 167772160*pi/969969, 1e-8);
for rr = [2.25 3 3.75]
    flux = 8*pi/3*integral(@(u) (fpp(u) + fp(u)/rr).*(fpp(u) + fp(u)/rr + f(u)/rr^2), -1, 1, 'AbsTol', 1e-12, 'RelTol', 1e-13);
    check(sprintf('Two shells: time-integrated flux at r = %.2f', rr), flux, target, 1e-8*target);
end
