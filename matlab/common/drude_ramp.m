function R = drude_ramp(sigma, k)
%DRUDE_RAMP  Single travelling mode through a Drude ramp w_p^2: 0.06^2 -> 0.10^2.
%   dE/dt = -i k B - J, dB/dt = -i k E, dJ/dt = w_p^2(t) E (c = eps0 = 1),
%   w_p^2(t) = n1 + (n2 - n1) Phi(t/sigma) (Gaussian time derivative of std sigma).
%   Returns energy fractions after the ramp: forward a, backward b, stationary s,
%   total U, the bound w1/w2 and the Wronskian check (max deviation).
n1 = 0.06^2; n2 = 0.10^2;
w1 = sqrt(k^2 + n1); w2 = sqrt(k^2 + n2);
Phi = @(x) 0.5*erfc(-x/sqrt(2));
rhs = @(t, z) [-1i*k*z(2) - z(3); -1i*k*z(1); (n1 + (n2 - n1)*Phi(t/sigma))*z(1)];
z0 = [1; k/w1; 1i*n1/w1];                       % pure forward mode, E = exp(-i w1 t)
T = 8*max(sigma, 1);
opt = odeset('RelTol', 1e-11, 'AbsTol', 1e-13);
[tt, Z] = ode45(rhs, [-T T], z0, opt);
e = Z(end,1); b = Z(end,2); j = Z(end,3);
dE = -1i*k*b - j;
ap = (e + 1i*dE/w2)/2; am = (e - 1i*dE/w2)/2;   % amplitudes of exp(-i w2 t) and exp(+i w2 t)
bs = b - k*(ap - am)/w2; js = j - 1i*n2*(ap - am)/w2;
R.forward = abs(ap)^2; R.backward = abs(am)^2;
R.stationary = (abs(bs)^2 + abs(js)^2/n2)/2;
R.U = (abs(e)^2 + abs(b)^2 + abs(j)^2/n2)/2;    % initial energy is 1
R.bound = w1/w2;
E = Z(:,1); B = Z(:,2); J = Z(:,3);
wr = -imag(conj(E).*(-1i*k*B - J))/w1;          % Wronskian, normalized to 1
R.wronskian = max(abs(wr - 1));
end
