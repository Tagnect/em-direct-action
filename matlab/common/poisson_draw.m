function k = poisson_draw(mu)
%POISSON_DRAW  Poisson random numbers by inversion of the cumulative distribution,
%   starting at the mode (base MATLAB/Octave; no toolbox). mu: array of means.
k = zeros(size(mu));
for i = 1:numel(mu)
    m = mu(i); if m <= 0, continue; end
    u = rand; j = floor(m);
    F = gammainc(m, j + 1, 'upper');            % P(X <= j)
    p = exp(j*log(m) - m - gammaln(j + 1));     % P(X = j)
    if u <= F
        while j > 0 && u <= F - p
            F = F - p; p = p*j/m; j = j - 1;
        end
    else
        while u > F
            j = j + 1; p = p*m/j; F = F + p;
        end
    end
    k(i) = j;
end
end
