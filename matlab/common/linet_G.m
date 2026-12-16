function G = linet_G(a, b, theta, withMonopole)
%LINET_G  Static Green function of a point charge in Schwarzschild (M = 1).
%   Copson's closed form, with Linet's (1976) monopole term 1/(a b) when
%   withMonopole is true, for points at radii a, b separated by angle theta.
%   Analytic in a, b, theta (used with complex-step differentiation).
c = cos(theta);
delta = (a - b).^2 + 4*(a - 1).*(b - 1).*sin(theta/2).^2 - sin(theta).^2;   % 1 - cos = 2 sin^2(theta/2)
G = (((a - 1).*(b - 1) - c)./sqrt(delta) + double(withMonopole))./(a.*b);
end
