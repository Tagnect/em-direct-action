function F = fw_form_factor_spacelike(q, profile, rmax)
%FW_FORM_FACTOR_SPACELIKE  Form factor of the static potential (Section 2.17).
%   F(q) = 1 + q int_0^inf (g(rho) - 1) sin(q rho) d rho, with q = sqrt(eps) Q / (hbar c)
%   and g from fw_static_shape. The integral is cut at rmax (default 200 for the box,
%   40 for the Gaussian); the neglected tail is below 1e-8.
if nargin < 3
    if strcmp(profile, 'box'), rmax = 200; else, rmax = 40; end
end
F = ones(size(q));
if strcmp(profile, 'box')
    f = @(r) fw_static_shape(r, 'box') - 1;
else
    % tabulate the Gaussian shape once, then interpolate (smooth function)
    rg = [linspace(0, 6, 1201) linspace(6.02, rmax, 800)];
    gg = fw_static_shape(rg, 'gauss');
    f = @(r) interp1(rg, gg, r, 'spline') - 1;
end
for k = 1:numel(q)
    qq = q(k);
    if qq == 0, continue; end
    br = unique([0 1 2 4 8 16 32 64 128 rmax]); br = br(br <= rmax); acc = 0;
    for i = 1:numel(br) - 1
        acc = acc + integral(@(r) f(r).*sin(qq*r), br(i), br(i+1), 'AbsTol', 1e-11, 'RelTol', 1e-9);
    end
    F(k) = 1 + qq*acc;
end
end
