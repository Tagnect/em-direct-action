function P = params()
%PARAMS  Constants and material parameters shared by the scripts.
P.lambda  = 612.0;             % Eu3+ emission wavelength in vacuum (nm)
P.n1      = 1.50;              % spacer index
P.eps1    = P.n1^2;
P.eps_ag1 = -16 + 0.5i;        % silver, single-interface model (Sections 2.7, Tables 5.3-5.4)
P.eps_ag2 = (0.06 + 4.11i)^2;  % silver, two-interface fit (Table 5.17)
% SI constants (CODATA 2018/2022)
P.c    = 299792458;
P.G    = 6.67430e-11;
P.Msun = 1.98892e30;
P.GMsun = 1.32712440018e20;
P.sigmaT = 6.6524587321e-29;
P.parsec = 3.0856775814913673e16;
P.re   = 2.8179403262e-15;     % classical electron radius
P.me   = 9.1093837139e-31;     % electron mass (CODATA 2022)
P.u    = 1.66053906892e-27;    % atomic mass unit
P.e    = 1.602176634e-19;
P.eps0 = 8.8541878188e-12;
P.year = 365.25*86400;
end
