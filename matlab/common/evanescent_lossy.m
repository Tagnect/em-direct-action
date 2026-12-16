function v = evanescent_lossy(d, absEps, relLoss, P)
%EVANESCENT_LOSSY  Evanescent (s > 1) part of M_perp for eps_m = -absEps*(1 - i*relLoss).
%   Second method for the surface mode: direct quadrature of the narrow peak,
%   resolved with geometric subintervals on both sides of the pole. As
%   relLoss -> 0 it tends to the analytic residue used in lossless_mirror.
b = absEps*(1 - 1i*relLoss)/P.eps1;
pole = 1/sqrt(b - 1);
kd = 2*pi*P.n1*d/P.lambda;
dens = @(t) 1.5*(1 + t.^2).*exp(-2*kd*t).*imag((b*t + sqrt(1 + b + t.^2))./(b*t - sqrt(1 + b + t.^2)));
top = max(4, 32/kd);
c = real(pole);
grid = [0, c, top];
h = abs(imag(pole));
while h < 2*top
    for v = [c - h, c + h]
        if v > 0 && v < top, grid(end+1) = v; end %#ok<AGROW>
    end
    h = 4*h;
end
grid = sort(grid);
v = 0;
for k = 1:numel(grid) - 1
    v = v + integral(dens, grid(k), grid(k+1), 'AbsTol', 1e-13, 'RelTol', 1e-9);
end
end
