%S01_FOKKER_BASICS  Sections 2.2-2.6: Coulomb law, Schott term, transversality.
fprintf('\n== S01  Fokker action basics (Sections 2.2, 2.5, 2.6) ==\n');

% Coulomb from the Fokker action: integral over t_b of delta((t_a-t_b)^2 - r^2)
% equals 2 x 1/(2r) = 1/r.  The delta is represented by a narrow Gaussian.
r = 3.7; w = 1e-3; h = 50*w/r;
delta = @(x) exp(-x.^2/(2*w^2))/(sqrt(2*pi)*w);
I = 0;
for root = [-r r]      % the two roots of the delta: retarded and advanced
    I = I + integral(@(tb) delta(tb.^2 - r^2), root - h, root + h, 'Waypoints', root, 'AbsTol', 1e-13, 'RelTol', 1e-12);
end
check('Coulomb: int delta((ta-tb)^2-r^2) dtb = 1/r', I*r, 1, 1e-6);

% Schott boundary term over one eighth of a cycle of x = A cos(wt), A = w = C = 1
work = integral(@(t) -sin(t).^2, 0, pi/4);
rad  = integral(@(t)  cos(t).^2, 0, pi/4);
bnd  = sin(pi/4)*cos(pi/4);
check('Schott: work of the reaction (C A^2 w^3)', work, -0.1427, 5e-5);
check('Schott: radiated energy', rad, 0.6427, 5e-5);
check('Schott: boundary term = radiated + work', rad + work, bnd, 1e-12);
check('Schott: boundary term value', bnd, 0.5, 1e-12);

% Transversality on the null cone: k = w(1,n), charge conservation rho = n.J,
% J_a.J_b (Minkowski) = rho_a rho_b - Ja.Jb = -Jperp_a.Jperp_b
rng(1);
maxerr = 0; maxerr2 = 0;
for trial = 1:200
    n = randn(3,1); n = n/norm(n);
    Ja = randn(3,1) + 1i*randn(3,1); Jb = randn(3,1) + 1i*randn(3,1);
    ra = n.'*Ja; rb = n.'*Jb;                         % rho = J_parallel
    lhs = ra*conj(rb) - Ja.'*conj(Jb);
    Pa = Ja - n*(n.'*Ja); Pb = Jb - n*(n.'*Jb);
    maxerr = max(maxerr, abs(lhs + Pa.'*conj(Pb)));
    % off the cone: |k| = kk, J_par = w rho/|k|  =>  extra term -(k.k)/|k|^2 rho rho*
    w0 = randn; kk = abs(randn) + 0.1; kv = kk*n;
    ra = (n.'*Ja)*kk/w0; rb = (n.'*Jb)*kk/w0;
    lhs = ra*conj(rb) - Ja.'*conj(Jb);
    rhs = -Pa.'*conj(Pb) - (w0^2 - kk^2)/kk^2*ra*conj(rb);
    maxerr2 = max(maxerr2, abs(lhs - rhs));
end
check('Transversality identity on the cone (max error, 200 draws)', maxerr, 0, 1e-12);
check('Off-cone identity with -(k.k)/|k|^2 rho rho* (max error)', maxerr2, 0, 1e-10);

% Angular distribution of transactions: density (3/8pi) sin^2(theta) dOmega
frac = @(a) integral(@(th) sin(th).^3, pi/2 - a, pi/2 + a)/(4/3);
check('Fraction of transactions within +-10 deg of the perpendicular', 100*frac(10*pi/180), 26, 0.5);
check('Fraction within +-45 deg', 100*frac(45*pi/180), 88, 0.5);
check('Fraction exactly along the force axis (measure of theta=0)', 3/8*integral(@(th) sin(th).^3, 0, 1e-9), 0, 1e-20);
