function [L, M] = wave_matrix(w, k, eps, mu)
%WAVE_MATRIX  Plane-wave operators of a local, linear, homogeneous medium.
%   L (3x3) acts on E:  L = w^2 eps + K mu^{-1} K,  K E = k x E   (det L = w^2 W(k)).
%   M (4x4) acts on the potentials (phi, A) for mu = 1, with M*[w; k] = 0:
%     M = [k.eps.k, -w k'.eps; -w eps.k, w^2 eps - |k|^2 I + k k'].
%   Used for the Fresnel quartic W and the direct-interaction kernel (Section 2.9).
k = k(:);
K = [0 -k(3) k(2); k(3) 0 -k(1); -k(2) k(1) 0];
L = w^2*eps + K*(mu\K);
if nargout > 1
    M = zeros(4);
    M(1,1) = k.'*eps*k;
    M(1,2:4) = -w*(k.'*eps);
    M(2:4,1) = -w*(eps*k);
    M(2:4,2:4) = w^2*eps - (k.'*k)*eye(3) + k*k.';
end
end
