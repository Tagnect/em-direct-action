function Ff = fw_form_factor_table(profile)
%FW_FORM_FACTOR_TABLE  Timelike form factor of the cone of finite width, from
%   data/form_factor_timelike.csv (direct Fourier transform in the timelike region).
%   Returns a function handle F(q): cubic spline inside the table, 1 - c q^4 below
%   its first point (no term in q^2) and 0 above q = 20.
here = fileparts(mfilename('fullpath'));
T = dlmread(fullfile(here, '..', '..', 'data', 'form_factor_timelike.csv'), ',', 1, 0);
q = T(:,1);
switch profile
    case 'box',   F = T(:,2);
    case 'gauss', F = T(:,3);
    otherwise, error('fw_form_factor_table: unknown profile %s', profile);
end
c4 = (1 - F(1))/q(1)^4;
pp = spline(q, F);
Ff = @(x) (x < q(1)).*(1 - c4*x.^4) + (x >= q(1) & x <= q(end)).*ppval(pp, min(max(x, q(1)), q(end)));
end
