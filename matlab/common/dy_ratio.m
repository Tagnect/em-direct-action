function R = dy_ratio(m, F, ru)
%DY_RATIO  Ratio of the q qbar -> l+ l- cross section with the photon propagator
%   multiplied by the form factor F to the Standard Model value (Section 2.17).
%   m: invariant mass (GeV), F: form factor at each m, ru: u/d luminosity ratio
%   (default 2.5). Chiral amplitudes with full gamma-Z interference.
if nargin < 3, ru = 2.5; end
MZ = 91.1876; GZ = 2.4952; s2 = 0.23122; sw = sqrt(s2); cw = sqrt(1 - s2);
gLR = @(T3, Q) [(T3 - Q*s2)/(sw*cw), -Q*s2/(sw*cw)];
gl = gLR(-0.5, -1); Ql = -1;
qu = {2/3, gLR(0.5, 2/3)}; qd = {-1/3, gLR(-0.5, -1/3)};
sig = @(FF, qq) local_sig(m, FF, qq, Ql, gl, MZ, GZ);
R = (ru*sig(F, qu) + sig(F, qd))./(ru*sig(ones(size(m)), qu) + sig(ones(size(m)), qd));
end

function t = local_sig(m, F, qq, Ql, gl, MZ, GZ)
Qq = qq{1}; gq = qq{2}; sh = m.^2; prop = 1./(sh - MZ^2 + 1i*MZ*GZ); t = 0;
for i = 1:2
    for j = 1:2
        t = t + abs(Qq*Ql*F./sh + gq(i)*gl(j)*prop).^2;
    end
end
end
