function m = iso_coverage(d, eps2, eps3, P)
%ISO_COVERAGE  Isotropic average (M_perp + 2 M_par)/3 of the coverage tensor.
M = cps_coverage(d, eps2, eps3, P);
m = (M(1,1) + 2*M(2,1))/3;
end
