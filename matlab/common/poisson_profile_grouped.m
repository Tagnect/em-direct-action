function [f, z] = poisson_profile_grouped(n, b0, A, K, G, z)
%POISSON_PROFILE_GROUPED  As poisson_profile, but the Poisson terms are evaluated on
%   groups of bins: counts G*n and expectations G*((b0 + A z).*K), with G a 0/1
%   matrix (one row per group). Used to merge mass bins with the same nuisances.
if nargin < 6 || isempty(z), z = zeros(size(A, 2), 1); end
ng = G*n; Bm = G*(A.*repmat(K, 1, size(A, 2)));
mug = @(zz) G*((b0 + A*zz).*K);
obj = @(zz) 2*sum(mug(zz) - ng.*log(mug(zz))) + zz'*zz;
f = obj(z);
for it = 1:100
    mg = mug(z);
    g = 2*Bm'*(1 - ng./mg) + 2*z;
    H = 2*Bm'*(Bm.*repmat(ng./mg.^2, 1, size(A, 2))) + 2*eye(numel(z));
    dz = -H\g; t = 1; dec = g'*dz;
    while true
        zn = z + t*dz;
        if all(mug(zn) > 0)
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
