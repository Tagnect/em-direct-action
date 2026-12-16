%S13_GRAVITY_ESTIMATES  Section 2.15, Table 5.14: orders of magnitude.
fprintf('\n== S13  Gravitation of the nonlocal energy: estimates (Section 2.15, Table 5.14) ==\n');
P = params();
N = [1 2 1e6 1e12];
check('Body of N equal charges: F_Fokker/F_Maxwell = 1 - 1/N', 1 - 1./N, [0 0.5 0.999999 1 - 1e-12], 1e-15);
Rearth = 6.371e6;
check('Electron at the Earth''s surface: Smith-Will force / weight = r_e/R', P.re/Rearth, 4.4e-22, 0.05e-22);
check('Electron on a neutron star (12 km)', P.re/12e3, 2.3e-19, 0.05e-19);
k_neutral = P.re*P.me/P.u;       % per (2Z/A), force/weight times R
check('Neutral matter, Earth''s surface: coefficient of (2Z/A)', k_neutral/Rearth, 2.4e-25, 0.05e-25);
check('Neutral matter, neutron star: coefficient of (2Z/A)', k_neutral/12e3, 1.3e-22, 0.05e-22);
ZA = @(Z, A) 2*Z/A;
dTiPt = (ZA(22, 47.867) - ZA(78, 195.084))*k_neutral/(Rearth + 710e3);
check('Ti - Pt difference in the MICROSCOPE orbit (710 km)', dTiPt, 2.5e-26, 0.15e-26);
rQ = sqrt(P.G*P.e^2/(4*pi*P.eps0*P.c^4));
check('Reissner-Nordstrom length of the electron (m)', rQ, 1.4e-36, 0.05e-36);
capt = @(Msun, Dpc) 27*(P.GMsun*Msun/P.c^2)^2/(4*(Dpc*P.parsec)^2);
check('Sgr A* (4.3e6 Msun, 8.2 kpc): captured fraction', capt(4.3e6, 8.2e3), 4.3e-21, 0.1e-21);
check('M87* (6.5e9 Msun, 16.8 Mpc): captured fraction', capt(6.5e9, 16.8e6), 2.3e-21, 0.1e-21);
