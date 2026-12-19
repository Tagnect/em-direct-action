function [A, nkeep, nneg] = nuisance_modes(V)
%NUISANCE_MODES  Gaussian nuisance modes of a background covariance V: the
%   eigenvectors scaled by sqrt(eigenvalue), keeping eigenvalues above 1e-6 of the
%   largest (small negative eigenvalues, from rounding of the published table, drop out).
V = (V + V')/2; [U, L] = eig(V); lam = diag(L); keep = lam > 1e-6*max(lam);
A = U(:, keep)*diag(sqrt(lam(keep))); nkeep = sum(keep); nneg = sum(lam < 0);
end
