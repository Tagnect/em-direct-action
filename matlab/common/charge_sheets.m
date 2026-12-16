function out = charge_sheets(h, tauPump, ts, reads)
%CHARGE_SHEETS  Time refraction by direct action with parallel charge sheets (Table 5.18).
%   One-dimensional sheets with spacing h = dx = dt (h = 1 is the run in the
%   manuscript). The field on each sheet is the sum of the retarded fields of
%   all sheets, E_i(t) = -(1/2) sum_j K_j(t - |x_i - x_j|), computed with the
%   equivalent O(N) right/left running sums R and L. Probe source sheet at
%   x = 0 (vacuum), Drude medium for x >= 150. The medium currents are
%   updated with the mean of the field at the two ends of each step.
%   tauPump = 0: sudden switch at t = ts; otherwise the pump intensity is
%   proportional to exp(-((t - ts)/tauPump)^2).
%   out(k,:) = [U, W] at the physical times reads(k): probe energy inside the
%   medium (field + electrons) and accumulated work of the w_p-change term.
Lx = 3200; med0 = 150; n0 = 200; sig = 60; w1 = 2*pi/40; wp1 = 0.06; wp2 = 0.10;
N = round(Lx/h); m0 = round(med0/h); nsteps = round(max(reads)/h);
tg = (0:nsteps)*h;
if tauPump > 0
    Ip = exp(-((tg - ts)/tauPump).^2);
else
    Ip = double(abs(tg - ts) < h/2);
end
a_t = (wp1^2 + (wp2^2 - wp1^2)*cumsum(Ip)/sum(Ip))*h^2;
K = zeros(1, N); R = K; L = K; E = K;
med = (0:N-1) >= m0;
W = 0; a_old = a_t(1);
readn = round(reads/h); out = zeros(numel(reads), 2);
for n = 1:nsteps
    a = a_t(n + 1);
    W = W + sum(K(med).^2)/2*(1/a - 1/a_old); a_old = a;
    A = -0.5*([0, R(1:end-1)] + [L(2:end), 0]);           % retarded field of the other sheets
    Kn = zeros(1, N);
    Kn(1) = sin(w1*n*h)*exp(-((n*h - n0)/sig)^2);         % prescribed probe current
    Kn(med) = (K(med) + 0.5*a*(E(med) + A(med)))/(1 + a/4);
    R = [0, R(1:end-1)] + Kn; L = [L(2:end), 0] + Kn;
    K = Kn; E = A - 0.5*K; B = -0.5*(R - L);
    hit = find(readn == n);
    if ~isempty(hit)
        dens = 0.5*(E.^2 + B.^2) + K.^2/(2*a);
        out(hit, :) = repmat([sum(dens(med)), W], numel(hit), 1);
    end
end
end
