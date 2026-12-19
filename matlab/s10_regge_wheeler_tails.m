%S10_REGGE_WHEELER_TAILS  Section 2.13, Table 5.12: power-law tails in Schwarzschild.
fprintf('\n== S10  Tails of the Green function in Schwarzschild (Section 2.13, Table 5.12) ==\n');
h = 0.2; tmax = 1650; robs = 30;
expo = zeros(1, 2); T = cell(1, 2); Y = cell(1, 2);
for l = 1:2
    [t, psi] = regge_wheeler(l, h, false, tmax, robs);
    sel = t >= 600 & t <= 1600;
    [~, ip] = max(abs(psi)); tpk = t(ip);                % arrival of the direct pulse
    c = polyfit(log(t(sel) - tpk), log(abs(psi(sel))), 1); expo(l) = c(1);
    c0 = polyfit(log(t(sel)), log(abs(psi(sel))), 1);
    a = abs(interp1(t, psi, [200 800 1600]));
    fprintf('         (info) l = %d: |psi| at t = 200, 800, 1600: %.2e %.2e %.2e; peak %.3f\n', l, a, max(abs(psi)));
    tab = [0.912 1.9e-3 2.9e-8 6.9e-10 -5.43; 0.766 2.6e-4 9.2e-11 5.1e-13 -7.53];   % Table 5.12
    check(sprintf('Table 5.12, l = %d: peak and |psi| at t = 200, 800, 1600 (2 digits)', l), ...
          [max(abs(psi)) a]./tab(l, 1:4), [1 1 1 1], [0.001 0.03 0.03 0.03]);
    check(sprintf('Table 5.12, l = %d: exponent fitted against t (600 <= t <= 1600)', l), c0(1), tab(l, 5), 0.005);
    T{l} = t; Y{l} = psi;
end
check('Tail exponent (time since the direct pulse), l = 1 and 2: Price -(2l+3)', expo, [-5 -7], 0.1);
% flat space: no tail after the pulse (Huygens' principle)
[tf, pf] = regge_wheeler(1, h, true, 900, robs);
late = max(abs(pf(tf > 300)))/max(abs(pf));
sch = abs(interp1(T{1}, Y{1}, 800))/max(abs(Y{1}));
fprintf('         (info) flat l = 1: max |psi| after t = 300, relative to the peak: %.1e\n', late);
check('Flat space: late signal / Schwarzschild tail at t = 800 (orders below)', late/sch < 1e-3, 1, 0);
