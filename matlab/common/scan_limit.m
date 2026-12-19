function [lim, best] = scan_limit(sg, q, thr)
%SCAN_LIMIT  Upper bound from a profile-likelihood scan q(sg) = -2 Delta ln L:
%   the first crossing of thr above the minimum, interpolated linearly in q
%   against log(sg). Returns Inf if there is no crossing, and the best-fit sg.
if nargin < 3, thr = 2.71; end
[~, i0] = min(q); best = sg(i0);
j = find(q(:)' > thr & (1:numel(q)) > i0, 1);
if isempty(j), lim = Inf; return; end
ls = log(max(sg(j-1:j), 1e-9));
lim = exp(interp1(q(j-1:j), ls, thr));
end
