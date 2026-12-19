function [f, z] = poisson_profile(n, b0, A, K, z, c)
%POISSON_PROFILE  Profile out Gaussian background nuisances (Sections 2.17).
%   Minimizes  f(z) = 2 sum(mu - n log mu) + z'z,  mu = (b0 + A z) .* K,
%   by Newton's method with backtracking (f is convex in z). n: counts,
%   b0: background, A: nuisance modes (columns), K: signal factor, z: start.
%   Optional c: centre of the Gaussian constraint, (z - c)'(z - c) in place of z'z
%   (auxiliary measurements of pseudo-experiments).
if nargin < 5 || isempty(z), z = zeros(size(A, 2), 1); end
if nargin < 6 || isempty(c), c = zeros(size(A, 2), 1); end
obj = @(zz) 2*sum((b0 + A*zz).*K - n.*log((b0 + A*zz).*K)) + (zz - c)'*(zz - c);
f = obj(z);
for it = 1:100
    mu = (b0 + A*z).*K;
    g = 2*A'*(K.*(1 - n./mu)) + 2*(z - c);
    H = 2*A'*(A.*repmat(n.*K.^2./mu.^2, 1, size(A, 2))) + 2*eye(numel(z));
    dz = -H\g; t = 1; dec = g'*dz;
    while true
        zn = z + t*dz; mun = (b0 + A*zn).*K;
        if all(mun > 0)
            fn = obj(zn);
            if fn <= f + 1e-4*t*dec, break; end
        end
        t = t/2;
        if t < 1e-12, zn = z; fn = f; break; end
    end
    z = zn; df = f - fn; f = fn;
    if abs(dec) < 1e-11 || df < 1e-13, break; end
end
end
