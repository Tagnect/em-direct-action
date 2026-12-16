%S11_AXION_SKEWON  Section 2.14, Table 5.13: principal, axion and skewon parts.
fprintf('\n== S11  Axion and skewon parts (Section 2.14, Table 5.13) ==\n');
% k = 1 along z, transverse fields (Ex, Ey): w^2 eps_perp E = k^2 E
k = 1;
% real skewon: eps_xy = -eps_yx = 0.2 (antisymmetric, real)
ep = [1 0.2; -0.2 1];
w = sqrt(k^2./eig(ep));
check('Real skewon: complex frequencies 0.98542 +- 0.09758i', sort([real(w(1)) abs(imag(w(1)))]), sort([0.98542 0.09758]), 1e-4);
check('Real skewon: eps is not Hermitian (|eps - eps^H| > 0)', norm(ep - ep') > 0.1, 1, 0);
% imaginary skewon: eps_xy = -eps_yx = 0.2i (Hermitian): circular birefringence without loss
ep = [1 0.2i; -0.2i 1];
w = sort(real(sqrt(k^2./eig(ep))));
check('Imaginary skewon: frequencies 0.91287 and 1.11803', w', [0.91287 1.11803], 1e-5);
check('Imaginary skewon: Hermitian', norm(ep - ep'), 0, 1e-15);
% constant axion: eps^{mu nu rho sigma} k_nu k_rho = 0
e4 = zeros(4,4,4,4); p = perms(1:4);
for r = 1:size(p,1)
    q = p(r,:); Pm = eye(4); Pm = Pm(q,:); e4(q(1),q(2),q(3),q(4)) = det(Pm);
end
kv = randn(4,1); C = zeros(4);
for a = 1:4, for d = 1:4, C(a,d) = kv.'*squeeze(e4(a,:,:,d))*kv; end, end
check('Constant axion: contribution to the wave operator', norm(C), 0, 1e-14);
% time-varying axion with d(alpha)/dt = m: w^2 = k^2 +- m k
m = 0.1;
check('Varying axion, k = 1: w = 1.048809, 0.948683', [sqrt(1 + m) sqrt(1 - m)], [1.048809 0.948683], 1e-6);
w = sqrt(complex(0.05^2 - m*0.05));
check('Varying axion, k = 0.05: imaginary branch w = 0.05i', [real(w) imag(w)], [0 0.05], 1e-12);
% polarization rotation beta = (1/2) Delta alpha
check('Rotation of polarization for Delta alpha = 0.6 rad', 0.5*0.6, 0.3, 0);
