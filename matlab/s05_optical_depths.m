%S05_OPTICAL_DEPTHS  Section 2.8 and Table 5.1: Thomson optical depth along null rays.
fprintf('\n== S05  Thomson optical depths (Section 2.8, Table 5.1) ==\n');
P = params();
H0 = 67.7e3/(1e6*P.parsec);                    % 1/s
ne0 = 0.221;                                   % m^-3, full ionization
pref = ne0*P.sigmaT*P.c/H0;
check('Prefactor n_e0 sigma_T c / H0', pref, 2.0e-3, 5e-5);
% future, full ionization: tau = pref * int_1^inf a^-3 da/(a^2 E(a)) * a^2 ... = pref*int a^-4 * a^3 ... 
Om = 0.315; OL = 1 - Om;
E = @(a) sqrt(Om./a.^3 + OL);
tauL = pref*integral(@(a) a.^-3./(a.*E(a)), 1, Inf);
check('LCDM future (Omega_m = 0.315): closed form 2/(3(1+sqrt(1-Om)))', tauL, pref*2/(3*(1 + sqrt(1 - Om))), 1e-12);
check('LCDM future optical depth', tauL, 7.33e-4, 5e-6);
tauE = pref*integral(@(a) a.^-2.5, 1, Inf);
check('Einstein-de Sitter future optical depth', tauE, 1.34e-3, 5e-6);
check('LCDM: fraction never scattered (%)', 100*exp(-tauL), 99.93, 0.005);
t1 = 1/(ne0*P.sigmaT*P.c)/P.year;
check('Steady state: tau = 1 after (years)', t1/1e12, 7.2, 0.05);
% comoving distance reachable in the future
cH = P.c/H0;   % m
chi = cH*integral(@(a) 1./(a.^2.*E(a)), 1, Inf);
check('Maximum comoving distance of a ray (billion light-years)', chi/(P.c*P.year)/1e9, 16.6, 0.05);
% past: CAMB ionization history (data/camb_opacity.csv)
here = fileparts(mfilename('fullpath'));
T = dlmread(fullfile(here, '..', 'data', 'camb_opacity.csv'), ',', 2, 0);
z = T(:,1); op = T(:,3); H = T(:,4);
tL = cumtrapz(z, op./H);
HE = (67.7e3/P.c)*(1 + z).^1.5;               % 1/Mpc, Einstein-de Sitter
tE = cumtrapz(z, op./HE);
zz = [7.7 1100 1200 1500];
check('LCDM past tau at z = 7.7, 1100, 1200, 1500', interp1(z, tL, zz), [0.053 1.18 3.2 22.73], [0.001 0.005 0.05 0.01]);
check('LCDM: z where tau = 1', interp1(tL, z, 1), 1085, 1);
check('EdS past tau at z = 7.7, 1100, 1200, 1500', interp1(z, tE, zz), [0.030 0.75 2.1 15], [0.001 0.005 0.05 0.1]);
check('EdS: z where tau = 1', interp1(tE, z, 1), 1127, 1);
