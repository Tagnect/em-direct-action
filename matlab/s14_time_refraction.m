%S14_TIME_REFRACTION  Section 2.12, Table 5.18: single mode, probe packet, two populations.
fprintf('\n== S14  Time refraction in the continuum (Section 2.12, Table 5.18) ==\n');
p1 = 0.06; p2 = 0.10; n1 = p1^2; n2 = p2^2;
k = 0.14520; w1 = sqrt(k^2 + n1); w2 = sqrt(k^2 + n2);
r = w1/w2;
check('New frequency sqrt(k^2 + wp2^2) for the measured k = 0.14518', sqrt(0.14518^2 + n2), 0.17629, 5e-6);
check('Exact single-mode bound w1/w2 for k = 0.14520', r, 0.891123, 5e-7);
w0 = 2*pi/40; kc = sqrt(w0^2 - n1);
check('Exact carrier w0 = 2 pi/40: k and bound', [kc w0/sqrt(w0^2 - n1 + n2)], [0.145169 0.891089], 5e-7);
% sudden switch, projection on the three modes (E, B, J continuous)
a = (1 + r)^2/4; b = (1 - r)^2/4; U = 1 + 0.5*(n1/w1^2)*(n1/n2 - 1);
check('Sudden switch: forward, backward, stationary, total', [a b U - a - b U], [0.894086 0.002964 0.056278 0.953328], 1e-6);
check('Wronskian: |a|^2 - |b|^2 = w1/w2', a - b, r, 1e-15);
% continuous ramps: bound holds for every duration
for sg = [0.01 1 5 15 150]
    R = drude_ramp(sg, k);
    check(sprintf('Ramp sigma = %g: U = fwd + bwd + stat, U >= w1/w2, Wronskian', sg), ...
          [R.U - R.forward - R.backward - R.stationary, R.U >= R.bound - 1e-8, R.wronskian], [0 1 0], [1e-9 0 1e-7]);
end
R = drude_ramp(150, k);
check('Slow ramp: U -> w1/w2 (adiabatic limit)', R.U, r, 1e-8);
R = drude_ramp(0.01, k);
check('Very fast ramp reproduces the sudden projection', R.U, U, 1e-4);
% two populations: new carriers created at rest hold the missing energy
Krel = n1/(2*(k^2 + n1))*(1 - n1/n2);
check('Two populations: K_rel/U0 at the switch', Krel, 0.0467, 5e-5);
check('Field + mean drift + relative motion = initial energy', U + Krel, 1, 1e-14);
% collisionless two-population model integrated in time (sudden creation)
rhs = @(t, z) [-1i*k*z(2) - z(3) - z(4); -1i*k*z(1); n1*z(1); (n2 - n1)*z(1)];
[~, Z] = ode45(rhs, [0 300], [1; k/w1; 1i*n1/w1; 0], odeset('RelTol', 1e-12, 'AbsTol', 1e-14));
fld = 0.5*(abs(Z(:,1)).^2 + abs(Z(:,2)).^2);
eff = fld + 0.5*abs(Z(:,3) + Z(:,4)).^2/n2;
kin = fld + 0.5*(abs(Z(:,3)).^2/n1 + abs(Z(:,4)).^2/(n2 - n1));
check('Two populations in time: effective energy stays 1 - K_rel', max(abs(eff - (1 - Krel))), 0, 1e-8);
check('Two populations in time: field + both populations stays 1', max(abs(kin - 1)), 0, 1e-8);
% probe packet: average of the modal results over the energy spectrum of the probe
wgt = @(w) exp(-0.5*(60*(w - w0)).^2);
rr = @(w) w./sqrt(w.^2 - n1 + n2);
uu = @(w) 1 - 0.5*(n1./w.^2)*(1 - n1/n2);
vv = @(w) sqrt(1 - (n1./w.^2));
tr = @(w) 4*vv(w)./(1 + vv(w)).^2;              % transmission at the vacuum-Drude entrance
lo = p1 + 1e-9; hi = w0 + 14/60;
for withT = [0 1]
    if withT, ww = @(w) wgt(w).*tr(w); else, ww = wgt; end
    Z0 = integral(ww, lo, hi, 'AbsTol', 1e-14, 'RelTol', 1e-12);
    av = @(g) integral(@(w) ww(w).*g(w), lo, hi, 'AbsTol', 1e-14, 'RelTol', 1e-12)/Z0;
    m = [av(@(w) (1 + rr(w)).^2/4), av(@(w) (1 - rr(w)).^2/4), av(uu) - av(@(w) (1 + rr(w)).^2/4) - av(@(w) (1 - rr(w)).^2/4), av(uu), av(rr)];
    if withT
        check('Transmitted packet: fwd, bwd, stat, sudden, slow', m, [0.891786 0.003210 0.056652 0.951649 0.888576], 1e-6);
    else
        check('Gaussian packet: fwd, bwd, stat, sudden, slow', m, [0.891768 0.003211 0.056659 0.951638 0.888556], 1e-6);
        check('Gaussian packet: relative motion holds 1 - 0.951638', 1 - m(4), 0.0484, 5e-5);
    end
end
