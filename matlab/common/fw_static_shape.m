function g = fw_static_shape(rho, profile)
%FW_STATIC_SHAPE  Shape of the static potential of the cone of finite width (Section 2.17).
%   V(r) = g(r/sqrt(eps))/r, with g(rho) = 2 rho int_0^inf h(s^2 - rho^2) ds for the
%   profile h of delta(s^2) -> h(s^2/eps)/eps.
%   profile = 'box'   : h = 1/2 on [-1, 1]  (closed form)
%   profile = 'gauss' : h = exp(-u^2/2)/sqrt(2 pi)
g = zeros(size(rho));
switch profile
    case 'box'
        g = rho.*(sqrt(rho.^2 + 1) - sqrt(max(rho.^2 - 1, 0)));
    case 'gauss'
        h = @(u) exp(-u.^2/2)/sqrt(2*pi);
        for k = 1:numel(rho)
            r = rho(k); smax = sqrt(r^2 + 12);
            if r > 0
                g(k) = 2*r*integral(@(s) h(s.^2 - r^2), 0, smax, 'Waypoints', r, 'AbsTol', 1e-12, 'RelTol', 1e-10);
            end
        end
    otherwise
        error('fw_static_shape: unknown profile %s', profile);
end
end
