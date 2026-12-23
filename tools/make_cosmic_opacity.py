#!/usr/bin/env python3
"""Regenerate data/cosmic_opacity_P4.csv (Section 2.18).

Absorption optical depths (scattering excluded) of a photon emitted today, at 261
frequencies from 10 kHz to 2.42e30 Hz, towards the future and towards the past, by
process: free-free, photoionization of H I, He I and He II, pair production on the CMB
and on the extragalactic background light (EBL), and pair production on nuclei and
electrons (Bethe-Heitler; Maximon 1968 and Haug 1981 cross sections from their thresholds).
The weights w = tanh[(tau_f - tau_p)/2] of Section 2.18 are added for the two future
scenarios and the three past cuts.

This program was written for v1.0.5 independently of the one that produced the
v1.0.4 table, whose code was not archived. The model choices below are those stated in
Section 2.18 and in the P4 report; where they were not stated, the choice is marked
CHOICE and data/SOURCES.md records how the two tables differ. Version 1.0.6 extends the
future integration to ln a = 40 (at 25 it cut the photoionization of photons above
1 TeV, whose depths are below 1e-26); replaces the high-energy Bethe-Heitler formula, which
vanished below 3.42 MeV, by the cross sections of Maximon (1968) for nuclei and Haug (1981)
for electrons from their thresholds (1.022 and 2.044 MeV); and writes the edges of the
spectral bands, located by root finding, with the largest past cut that leaves w > 0
(data/cosmic_opacity_P4_edges.csv).

Input: data/camb_opacity.csv (CAMB 1.5.9, RECFAST), for x_e(z), n_e and H(z) at z <= 1501.
Usage: python tools/make_cosmic_opacity.py [--out data/cosmic_opacity_P4.csv]
                                           [--edges-out data/cosmic_opacity_P4_edges.csv]
Requires numpy, scipy, pandas. Runs in about two minutes. Quadrature: composite
Gauss-Legendre. Convergence, tested on every value above 1e-30 in every column: doubling
the panels changes none by more than 3.2e-6 (z_taup1) and no weight by more than 1.6e-7;
moving the future limit from ln a = 40 to 45 changes nothing.
"""
import argparse, pathlib
import numpy as np, pandas as pd
from scipy.constants import (c, e, h, k, m_e, epsilon_0, parsec, G, pi,
                             physical_constants, alpha as AFS, Stefan_Boltzmann)
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = pathlib.Path(__file__).resolve().parents[1]

# ---------------------------------------------------------------- parameters
H0_KMS = 67.7          # km/s/Mpc (Section 2.8)
OM_FUT = 0.315         # Omega_m of the future LCDM expansion (Section 2.8, S05)
OMBH2, OMCH2 = 0.02242, 0.120   # as in tools/make_camb_opacity.py
TCMB = 2.7255          # K
NEFF = 3.046
T_IGM = 5000.0         # K, intergalactic gas today (Gaikwad et al. 2017)
XHI_A = 2.06e-6        # neutral H fraction today, photoionization equilibrium with
                       # Gamma_HI = 4.5e-14 1/s (Fumagalli et al. 2017) at T_IGM
CLUMP_B = 10.0         # clumping factor of the free-free in future scenario B
I_COB, I_CIB = 24e-9, 26e-9     # W m^-2 sr^-1 (Driver et al. 2016)
T_COB, T_CIB = 3690.0, 30.7     # K, CHOICE: temperatures of the two diluted black bodies,
                                # fitted to the v1.0.4 table (gg_EBL within 2 %)
Z_CUTS = (1100.0, 1e4, 1e6)
NU = np.geomspace(1e4, 2.42e30, 261)

sigT = physical_constants['Thomson cross section'][0]
r_e = physical_constants['classical electron radius'][0]
MEC2 = m_e*c**2
MPC = 1e6*parsec
H0 = H0_KMS*1e3/MPC
EV = e

# ---------------------------------------------------------------- CAMB history
cam = np.loadtxt(ROOT/'data'/'camb_opacity.csv', delimiter=',', comments='#')
Z_C, XE_C, OP_C, HC_C = cam.T
NE0 = OP_C[0]/(sigT*MPC)                 # electrons today (He doubly ionized), m^-3
FHE = (XE_C[0] - 1)/2                    # n_He/n_H
NH0 = NE0/XE_C[0]
H_C = HC_C*c/MPC                         # 1/s
Z_CAMB = Z_C[-1]

# radiation + matter above the CAMB table, continuous with CAMB's H at z = 1501
rho_c100 = 3*(100e3/MPC)**2/(8*pi*G)     # kg/m^3 for h = 1
OMG_H2 = 4*Stefan_Boltzmann*TCMB**4/c**3/rho_c100
OMR_H2 = OMG_H2*(1 + 7/8*(4/11)**(4/3)*NEFF)
OMM_H2 = OMBH2 + OMCH2                   # neutrinos of 0.06 eV relativistic at z > 1501
def H_past(z):
    z = np.asarray(z, float)
    x, x1 = 1 + z, 1 + Z_CAMB
    hi = H_C[-1]*np.sqrt((OMM_H2*x**3 + OMR_H2*x**4)/(OMM_H2*x1**3 + OMR_H2*x1**4))
    return np.where(z <= Z_CAMB, np.interp(z, Z_C, H_C), hi)
def H_fut(a):
    return H0*np.sqrt(OM_FUT/a**3 + 1 - OM_FUT)

# ---------------------------------------------------------------- cross sections
SQ = np.sqrt(3)/pi
def gaunt(nu, T, Z):
    """Thermally averaged free-free Gaunt factor, Draine (2011) eq. 10.9."""
    return np.logaddexp(5.960 - SQ*np.log(Z*(nu/1e9)*(T/1e4)**-1.5), 1.0)
# Rybicki & Lightman (1979) eq. 5.18b, with the exact constant, converted to SI
_ecgs, _mcgs, _hcgs, _ccgs, _kcgs = 4.80320471e-10, m_e*1e3, h*1e7, c*1e2, k*1e7
C_FF = 4*_ecgs**6/(3*_mcgs*_hcgs*_ccgs)*np.sqrt(2*pi/(3*_kcgs*_mcgs))*1e-10
def alpha_ff(nu, T, ne, n1, n2):
    """Free-free absorption coefficient (1/m); n1: ions of charge 1, n2: of charge 2."""
    x = h*nu/(k*T)
    return C_FF*ne*T**-0.5*nu**-3*(-np.expm1(-x))*(n1*gaunt(nu, T, 1) + 4*n2*gaunt(nu, T, 2))

# Verner et al. (1996), ApJ 465, 487, Table 1: Eth, E0 (eV), sigma0 (Mb), ya, P, yw, y0, y1
VERNER = {'HI':   (13.60, 0.4298, 5.475e4, 32.88, 2.963, 0.0, 0.0, 0.0),
          'HeI':  (24.59, 13.61, 9.492e2, 1.469, 3.188, 2.039, 0.4434, 2.136),
          'HeII': (54.42, 1.720, 1.369e4, 32.88, 2.963, 0.0, 0.0, 0.0)}
def sigma_ph(E, ion):
    """Photoionization cross section (m^2); E in eV, zero below threshold."""
    Eth, E0, s0, ya, P, yw, y0, y1 = VERNER[ion]
    E = np.asarray(E, float)
    x = E/E0 - y0
    y = np.sqrt(x**2 + y1**2)
    F = ((x - 1)**2 + yw**2)*y**(0.5*P - 5.5)*(1 + np.sqrt(y/ya))**-P
    return np.where(E >= Eth, s0*1e-22*F, 0.0)

E_PN, E_PE = 2*MEC2/EV, 4*MEC2/EV          # pair thresholds (eV): nuclear field 1.022 MeV, electron field 2.044 MeV
K_BREAKS = (4.0, 4.6, 6.0, 14.0)            # k = E/mc^2 where the fits below change form
def sigma_pair_nuc(E):
    """Pair production in the field of a bare nucleus per unit Z^2 (m^2), E in eV: Maximon
    (1968), J. Res. NBS 72B, 79, eq. 8 (2 < k < 4) and eq. 10 (k >= 4), k = E/mc^2; Born
    approximation, unscreened (ionized gas), without Coulomb correction (Z <= 2)."""
    k = np.asarray(E, float)*EV/MEC2
    out = np.zeros_like(k)
    lo = (k > 2) & (k < 4); x = k[lo]
    ep = (2*x - 4)/(2 + x + 2*np.sqrt(2*x))
    out[lo] = 2*pi/3*(1 - 2/x)**3*(1 + ep/2 + 23*ep**2/40 + 11*ep**3/60 + 29*ep**4/960)
    hi = k >= 4; x = k[hi]; L = np.log(2*x); u = (2/x)**2
    out[hi] = (28/9*L - 218/27 + u*(6*L - 7/2 + 2/3*L**3 - L**2 - pi**2/3*L + 2*ZETA3 + pi**2/6)
               - u**2*(3/16*L + 1/8) - u**3*(29/2304*L - 77/13824))
    return AFS*r_e**2*out
ZETA3 = 1.2020569031595942
def sigma_pair_el(E):
    """Pair production in the field of a free electron (triplet production) (m^2), E in eV:
    Haug (1981), Z. Naturforsch. 36a, 413, eqs. 2-5 (fractional error < 0.3 %); eq. 4 is used
    for 6 < k < 14 and eq. 5 from k = 14, where the two overlap."""
    k = np.asarray(E, float)*EV/MEC2
    out = np.zeros_like(k)
    a = (k >= 4) & (k <= 4.6); d = k[a] - 4
    out[a] = (5.6 + 20.4*d - 10.9*d**2 - 3.6*d**3 + 7.4*d**4)*1e-3*d**2
    b = (k > 4.6) & (k <= 6); x = k[b]
    out[b] = 0.582814 - 0.29842*x + 0.04354*x**2 - 0.0012977*x**3
    m = (k > 6) & (k < 14); x = k[m]
    out[m] = (3.1247 - 1.3394*x + 0.14612*x**2)/(1 + 0.4648*x + 0.016683*x**2)
    g = k >= 14; x = k[g]; L = np.log(2*x)
    out[g] = 28/9*L - 218/27 + (27.9 - 11*L + 3.863*L**2 - 4/3*L**3)/x
    return AFS*r_e**2*out
def alpha_pair(E, n_nuc_Z2, n_el):
    """Pair-production absorption coefficient (1/m): nuclei (density weighted by Z^2) and electrons."""
    return n_nuc_Z2*sigma_pair_nuc(E) + n_el*sigma_pair_el(E)

XQ, WQ = roots_legendre(120)
QQ = (XQ + 1)*4.5
def alpha_bb(E, T, chunk=200000):
    """Breit-Wheeler absorption (1/m) of a photon of energy E (eV) in an isotropic black
    body at temperature T (K) (Gould & Schreder 1967); the angle-averaged cross section is
    integrated over y = s/(m c^2)^2 per photon of the field, y = y0 + q^2."""
    E, T = np.broadcast_arrays(np.asarray(E, float), np.asarray(T, float))
    out = np.zeros(E.shape)
    kT = k*T
    y0 = MEC2**2/(E*EV*kT)
    idx = np.flatnonzero(y0 < 700)
    for i in range(0, idx.size, chunk):
        j = idx[i:i+chunk]
        yy0 = y0.flat[j][:, None]
        y = yy0 + QQ**2
        r = yy0/y
        b = QQ/np.sqrt(y)
        cs = (3*sigT/16)*r*((3 - b**4)*(2*np.arctanh(b)) - 2*b*(2 - b*b))
        out.flat[j] = 16*pi*(kT.flat[j]/(h*c))**3*np.sum(WQ*4.5*y*cs*(-np.log1p(-np.exp(-y)))*2*QQ, axis=-1)
    return out
A_RAD = 4*Stefan_Boltzmann/c
K_COB = 4*pi*I_COB/c/(A_RAD*T_COB**4)    # dilution factors
K_CIB = 4*pi*I_CIB/c/(A_RAD*T_CIB**4)

# ---------------------------------------------------------------- quadrature
XG, WG = roots_legendre(10)
PANEL_SCALE = 1                           # raise to test convergence
def integrate(f, edges, panels=64, cumulative=False):
    """Composite Gauss-Legendre of f over each row's segments; edges is (rows, K) and
    nondecreasing. Returns the totals, and optionally panel right edges and running sums."""
    rows = edges.shape[0]
    tot = np.zeros(rows); R, S = [], []
    for j in range(edges.shape[1] - 1):
        lo, hi = edges[:, j], edges[:, j+1]
        npan = int(panels*PANEL_SCALE)
        w = (hi - lo)/npan
        left = lo[:, None] + w[:, None]*np.arange(npan)
        s = left[:, :, None] + 0.5*w[:, None, None]*(XG + 1)
        v = f(s.reshape(rows, -1)).reshape(s.shape)
        pan = np.sum(v*WG, axis=-1)*0.5*w[:, None]
        tot += pan.sum(1)
        if cumulative:
            R.append(left + w[:, None]); S.append(pan)
    if cumulative:
        return tot, np.hstack(R), np.cumsum(np.hstack(S), axis=1)
    return tot
def edges_from(lo, hi, breaks):
    """Per-row segment edges between lo and hi, split at every break inside."""
    lo = np.broadcast_to(lo, NU.shape).astype(float)
    hi = np.broadcast_to(hi, NU.shape).astype(float)
    b = np.column_stack([np.broadcast_to(x, NU.shape) for x in breaks]) if len(breaks) else np.zeros((NU.size, 0))
    b = np.clip(b, lo[:, None], hi[:, None])
    return np.sort(np.column_stack([lo, b, hi]), axis=1)

# ---------------------------------------------------------------- future
E0 = h*NU/EV
S_MAX = 40.0                              # ln a; beyond the H I threshold of a 10 PeV photon (34.2)
def fut_dl(s):                            # c dt per unit ln a
    return c/H_fut(np.exp(s))

def future_B_history():
    """Scenario B: the ultraviolet background vanishes today and the gas recombines, with
    T = T_IGM a^-2 (adiabatic). Case-B radiative recombination of H II, He II and He III
    (power laws below), no photoionization; the asymptotes are x_HI = 0.029 and
    y_HeII = 0.14, as in the P4 report. Returns x_HI, y_HeI, y_HeII as functions of ln a."""
    def rates(T):
        T4 = T/1e4
        aH = 2.59e-13*T4**-0.7                 # case B, Osterbrock & Ferland (2006)
        aHe2 = 2.72e-13*T4**-0.789             # He II -> He I, case B (CHOICE)
        aHe3 = 2*2.59e-13*(T4/4)**-0.7         # He III -> He II, hydrogenic scaling Z alpha(T/Z^2)
        return aH*1e-6, aHe2*1e-6, aHe3*1e-6   # m^3/s
    def rhs(s, y):
        a = np.exp(s); T = T_IGM/a**2
        xHII, yII, yIII = y
        nH = NH0/a**3
        ne = nH*(xHII + FHE*(yII + 2*yIII))
        aH, aHe2, aHe3 = rates(T)
        Hh = H_fut(a)
        return [-aH*ne*xHII/Hh, (aHe3*ne*yIII - aHe2*ne*yII)/Hh, -aHe3*ne*yIII/Hh]
    sol = solve_ivp(rhs, (0, S_MAX), [1 - XHI_A, 0.0, 1.0], method='Radau',
                    rtol=1e-10, atol=1e-14, dense_output=True)
    def hist(s):
        sh = np.shape(s)
        y = sol.sol(np.clip(np.ravel(s), 0, S_MAX)).reshape((3,) + sh)
        return 1 - y[0], 1 - y[1] - y[2], y[1]
    return hist, sol

def future():
    out = {}
    lnE = np.log(E0)
    # free-free, scenario A: ionization frozen, He doubly ionized
    def ff(s):
        a = np.exp(s); nH = NH0/a**3
        return alpha_ff(NU[:, None]/a, T_IGM/a**2, nH*(1 - XHI_A + 2*FHE), nH*(1 - XHI_A), FHE*nH)*fut_dl(s)
    out['ff'] = integrate(ff, edges_from(0, S_MAX, [1, 2, 4, 8, 14]), 64)
    out['ff_C10'] = CLUMP_B*out['ff']
    # photoionization: A, frozen x_HI (helium doubly ionized); B, recombining gas
    hist, _ = future_B_history()
    sth = {i: np.clip(lnE - np.log(VERNER[i][0]), 0, S_MAX) for i in VERNER}
    ed = edges_from(0, sth['HI'], [sth['HeI'], sth['HeII'], 1, 2, 4])
    def phA(s):
        a = np.exp(s)
        return NH0/a**3*XHI_A*sigma_ph(E0[:, None]/a, 'HI')*fut_dl(s)
    def phB(s):
        a = np.exp(s); nH = NH0/a**3; E = E0[:, None]/a
        xHI, yI, yII = hist(s)
        return nH*(xHI*sigma_ph(E, 'HI') + FHE*(yI*sigma_ph(E, 'HeI') + yII*sigma_ph(E, 'HeII')))*fut_dl(s)
    out['photo_A'] = integrate(phA, ed, 48)
    out['photo_B'] = integrate(phB, ed, 48)
    # pair production on the CMB and the EBL (both redshifting as a^-1)
    y0c = MEC2**2/(E0*EV*k*TCMB)
    sgg = np.clip(0.5*np.log(700/y0c), 0, S_MAX)
    out['gg_CMB'] = integrate(lambda s: alpha_bb(E0[:, None]/np.exp(s), TCMB/np.exp(s))*fut_dl(s),
                              edges_from(0, sgg, []), 48)
    def ebl(s):
        a = np.exp(s); E = E0[:, None]/a
        return (K_COB*alpha_bb(E, T_COB/a) + K_CIB*alpha_bb(E, T_CIB/a))*fut_dl(s)
    se = np.clip(0.5*np.log(700/(MEC2**2/(E0*EV*k*T_COB))), 0, S_MAX)
    out['gg_EBL'] = integrate(ebl, edges_from(0, se, []), 48)
    # pair production on nuclei (Z^2; Maximon 1968) and on electrons (Haug 1981), fully ionized gas
    sbh = np.clip(lnE - np.log(E_PN), 0, S_MAX)
    kb = [np.clip(lnE - np.log(kk*MEC2/EV), 0, S_MAX) for kk in K_BREAKS]
    out['BH'] = integrate(lambda s: alpha_pair(E0[:, None]/np.exp(s), NH0*(1 + 4*FHE)/np.exp(3*s),
                                               NH0*(1 + 2*FHE)/np.exp(3*s))*fut_dl(s),
                          edges_from(0, sbh, kb), 48)
    # Thomson scattering, listed for reference (not absorption)
    th = integrate(lambda u: NE0/np.exp(3*u)*sigT*fut_dl(u), edges_from(0, S_MAX, [1, 3, 8]), 64)
    out['thomson_scatt'] = th
    out['tau_f_A'] = out['ff'] + out['photo_A'] + out['gg_CMB'] + out['gg_EBL'] + out['BH']
    out['tau_f_B'] = out['ff_C10'] + out['photo_B'] + out['gg_CMB'] + out['gg_EBL'] + out['BH']
    return out

# ---------------------------------------------------------------- past
def saha_table():
    """Saha equilibrium of H and He above the CAMB table (CHOICE; the v1.0.4 table used
    approximate steps there). T = T_CMB (1 + z)."""
    z = np.geomspace(Z_CAMB, 2e6, 20000)
    T = TCMB*(1 + z); nH = NH0*(1 + z)**3
    Q = (2*pi*m_e*k*T/h**2)**1.5
    SH = Q*np.exp(-13.598*EV/(k*T)); S1 = 4*Q*np.exp(-24.587*EV/(k*T)); S2 = Q*np.exp(-54.418*EV/(k*T))
    lo, hi = np.log(1e-30*nH), np.log(nH*(1 + 2*FHE))
    for _ in range(200):                                  # bisection in ln n_e
        ne = np.exp(0.5*(lo + hi))
        x = SH/(ne + SH); xHI = ne/(ne + SH)
        d = 1 + S1/ne + S1*S2/ne**2
        yII, yIII = (S1/ne)/d, (S1*S2/ne**2)/d
        g = nH*(x + FHE*(yII + 2*yIII)) - ne
        lo, hi = np.where(g > 0, np.log(ne), lo), np.where(g > 0, hi, np.log(ne))
    return z, xHI, 1/d, yII, yIII

def gas_temperature():
    """Baryon temperature below z = 1501: Compton coupling to the CMB and adiabatic cooling,
    with x_e from CAMB; reionized gas heated to T_IGM in proportion to its ionized fraction
    (CHOICE)."""
    xe = lambda z: np.interp(z, Z_C, XE_C)
    def rhs(z, T):
        Tg = TCMB*(1 + z); x = xe(z)
        gC = 8*sigT*A_RAD*Tg**4*x/(3*m_e*c*(1 + FHE + x))
        return [2*T[0]/(1 + z) - gC*(Tg - T[0])/((1 + z)*H_past(z))]
    sol = solve_ivp(rhs, (Z_CAMB, 0), [TCMB*(1 + Z_CAMB)], method='Radau', rtol=1e-9, atol=1e-9,
                    dense_output=True)
    xres = np.interp(50.0, Z_C, XE_C)
    def T(z):
        z = np.asarray(z, float)
        Tb = sol.sol(np.clip(np.ravel(z), 0, Z_CAMB))[0].reshape(np.shape(z))
        r = np.where(z < 50, np.clip((np.interp(z, Z_C, XE_C) - xres)/(1 - xres), 0, 1), 0.0)
        return np.where(z > Z_CAMB, TCMB*(1 + z), Tb + r*(T_IGM - Tb))
    return T

def past(cuts=None, ztau=True):
    cuts = Z_CUTS if cuts is None else cuts
    zs, xs, yIs, yIIs, yIIIs = saha_table()
    Tgas = gas_temperature()
    def state(z):
        """Fractions x_HI (neutral H), y_HeI, y_HeII, y_HeIII (CAMB below 1501, split
        sequentially from x_e; Saha above, neutral fractions taken directly)."""
        xe = np.interp(z, Z_C, XE_C)
        xH = 1 - np.clip(xe, 0, 1)
        yII = np.where(xe <= 1 + FHE, np.clip((xe - 1)/FHE, 0, 1), 1 - np.clip((xe - 1 - FHE)/FHE, 0, 1))
        yIII = np.clip((xe - 1 - FHE)/FHE, 0, 1)
        yI = 1 - yII - yIII
        lz = np.log1p(z); lzs = np.log1p(zs)
        hiz = z > Z_CAMB
        for arr, tab in ((xH, xs), (yI, yIs), (yII, yIIs), (yIII, yIIIs)):
            arr[hiz] = np.exp(np.interp(lz[hiz], lzs, np.log(np.maximum(tab, 1e-300))))
        return xH, yI, yII, yIII
    def dl(u):                       # c dt per unit ln(1+z)
        return c/H_past(np.expm1(u))
    def ff(u):
        z = np.expm1(u); nH = NH0*(1 + z)**3
        xH, yI, yII, yIII = state(z)
        ne = nH*(1 - xH + FHE*(yII + 2*yIII))
        return alpha_ff(NU[:, None]*(1 + z), Tgas(z), ne, nH*(1 - xH + FHE*yII), nH*FHE*yIII)*dl(u)
    def ph(u):
        z = np.expm1(u); nH = NH0*(1 + z)**3; E = E0[:, None]*(1 + z)
        xH, yI, yII, yIII = state(z)
        return nH*(xH*sigma_ph(E, 'HI') + FHE*(yI*sigma_ph(E, 'HeI') + yII*sigma_ph(E, 'HeII')))*dl(u)
    def gg(u):
        z = np.expm1(u)
        return alpha_bb(E0[:, None]*(1 + z), TCMB*(1 + z))*dl(u)
    def bh(u):
        z = np.expm1(u)
        n = NH0*(1 + z)**3
        return alpha_pair(E0[:, None]*(1 + z), n*(1 + 4*FHE), n*(1 + 2*FHE))*dl(u)
    lnE = np.log(E0)
    uth = [np.clip(np.log(VERNER[i][0]) - lnE, 0, None) for i in VERNER]
    ubh = np.clip(np.log(E_PN) - lnE, 0, None)
    ukb = [np.clip(np.log(kk*MEC2/EV) - lnE, 0, None) for kk in K_BREAKS]
    ugg = np.clip(0.5*np.log(MEC2**2/(E0*EV*k*TCMB)/700), 0, None)
    fixed = [np.log1p(z) for z in (0.5, 2, 3.5, 5, 6, 7, 7.5, 8, 8.5, 10, 15, 30, 50, 200, 800,
                                   1000, 1100, 1200, 1300, 1400, 1501, 1700, 2000, 2500, 3000,
                                   4000, 6000, 8000, 1.2e4, 3e4, 1e5, 3e5)]
    out = {}
    for zc in cuts:
        U = np.log1p(zc); tag = {1100.0: 'z1100', 1e4: 'z1e4', 1e6: 'z1e6'}.get(zc, 'z%g' % zc)
        brk = fixed + uth + [ubh, ugg]
        ed = edges_from(0, U, brk)
        out['p_ff_' + tag] = integrate(ff, ed, 24)
        out['p_photo_' + tag] = integrate(ph, ed, 48)
        out['p_gg_' + tag] = integrate(gg, edges_from(ugg, U, fixed), 24)
        out['p_BH_' + tag] = integrate(bh, edges_from(ubh, U, fixed + ukb), 24)
        out['tau_p_' + tag] = out['p_ff_' + tag] + out['p_photo_' + tag] + out['p_gg_' + tag] + out['p_BH_' + tag]
    if not ztau:
        return out
    # redshift at which the cumulative past depth (cut 1e6) reaches 1
    tot = lambda u: ff(u) + ph(u) + gg(u) + bh(u)
    lo = np.zeros(NU.size); hi = np.full(NU.size, np.log1p(1e6)); base = np.zeros(NU.size)
    _, R, S = integrate(tot, edges_from(0, hi, fixed + uth + [ubh, ugg] + ukb), 24, cumulative=True)
    found = S[:, -1] >= 1
    for level in range(3):
        j = np.argmax(S + base[:, None] >= 1, axis=1)
        u1 = R[np.arange(NU.size), j]
        u0 = np.where(j > 0, R[np.arange(NU.size), j - 1], lo)
        s0 = np.where(j > 0, S[np.arange(NU.size), j - 1], 0.0) + base
        s1 = S[np.arange(NU.size), j] + base
        if level == 2:
            break
        lo, base = np.where(found, u0, 0.0), np.where(found, s0, 0.0)
        hi = np.where(found, u1, 0.0)
        _, R, S = integrate(tot, np.column_stack([lo, hi]), 200, cumulative=True)
    zt = np.where(found, np.expm1(u0 + (1 - s0)*(u1 - u0)/np.where(s1 > s0, s1 - s0, 1)), np.nan)
    out['z_taup1'] = zt
    fp = np.sqrt(NE0*(1 + 1e6)**3*e**2/(epsilon_0*m_e))/(2*pi)
    out['nu_over_nup_z1e6'] = NU*(1 + 1e6)/fp
    return out

COLS = ['nu_Hz', 'E_eV', 'ff', 'ff_C10', 'photo_A', 'photo_B', 'gg_CMB', 'gg_EBL', 'BH',
        'thomson_scatt', 'tau_f_A', 'tau_f_B', 'p_ff_z1100', 'p_ff_z1e4', 'p_ff_z1e6',
        'p_photo_z1100', 'p_photo_z1e4', 'p_photo_z1e6', 'p_gg_z1100', 'p_gg_z1e4', 'p_gg_z1e6',
        'p_BH_z1100', 'p_BH_z1e4', 'p_BH_z1e6', 'tau_p_z1100', 'tau_p_z1e4', 'tau_p_z1e6',
        'z_taup1', 'nu_over_nup_z1e6', 'w_A_z1100', 'w_A_z1e4', 'w_A_z1e6', 'w_B_z1100',
        'w_B_z1e4', 'w_B_z1e6']

def build():
    d = {'nu_Hz': NU, 'E_eV': E0}
    d.update(future()); d.update(past())
    for sc in 'AB':
        for tag in ('z1100', 'z1e4', 'z1e6'):
            d[f'w_{sc}_{tag}'] = np.tanh(0.5*(d['tau_f_' + sc] - d['tau_p_' + tag]))
    return pd.DataFrame({k_: d[k_] for k_ in COLS})

def evaluate(nu):
    """The same table at other frequencies (Hz)."""
    global NU, E0
    saved = NU, E0
    NU = np.asarray(nu, float); E0 = h*NU/EV
    try:
        return build()
    finally:
        NU, E0 = saved

# ---------------------------------------------------------------- band edges
# Section 2.18 quotes where a depth crosses 1 or a weight crosses 0. These are located
# with the model itself, not read off the 261-frequency grid (whose step is a factor 1.26):
# each sign change between neighbouring grid points is bracketed again with 21
# frequencies, twice, and the crossing is interpolated in ln(nu) inside the last bracket.
EDGE_SPECS = [('tau_f_A', 1.0, True), ('tau_p_z1e6', 1.0, True),
              ('w_B_z1100', 0.0, False), ('w_B_z1e4', 0.0, False), ('tau_f_B', 1.0, True)]
PEAK_SPECS = ['w_B_z1100', 'w_B_z1e4']

def edges(table, rounds=2, n=21):
    nu = table.nu_Hz.to_numpy(); rows = []
    for col, level, uselog in EDGE_SPECS:
        f = (lambda v: np.log(v) - np.log(level)) if uselog else (lambda v: v - level)
        g = f(table[col].to_numpy())
        for i in np.flatnonzero(np.sign(g[1:]) != np.sign(g[:-1])):
            lo, hi = nu[i], nu[i + 1]
            for _ in range(rounds):
                x = np.geomspace(lo, hi, n)
                gx = f(evaluate(x)[col].to_numpy())
                j = np.flatnonzero(np.sign(gx[1:]) != np.sign(gx[:-1]))[0]
                lo, hi, glo, ghi = x[j], x[j + 1], gx[j], gx[j + 1]
            c = np.exp(np.log(lo) + glo/(glo - ghi)*(np.log(hi) - np.log(lo)))
            rows.append(dict(quantity=f'{col} = {level:g}', grid_left_Hz=nu[i], grid_right_Hz=nu[i + 1],
                             nu_Hz=c, E_eV=h*c/EV, value=level))
    for col in PEAK_SPECS:
        i = int(np.argmax(table[col].to_numpy()))
        lo, hi = nu[max(i - 1, 0)], nu[min(i + 1, nu.size - 1)]
        for _ in range(rounds + 1):
            x = np.geomspace(lo, hi, n)
            v = evaluate(x)[col].to_numpy(); j = int(np.argmax(v))
            lo, hi = x[max(j - 1, 0)], x[min(j + 1, n - 1)]
        rows.append(dict(quantity=f'largest {col}', grid_left_Hz=nu[max(i - 1, 0)], grid_right_Hz=nu[min(i + 1, nu.size - 1)],
                         nu_Hz=x[j], E_eV=h*x[j]/EV, value=v[j]))
    rows.append(largest_positive_cut(table))
    return pd.DataFrame(rows)

def largest_positive_cut(table, n=81):
    """Largest redshift to which the past can extend with w > 0 somewhere in scenario B: the
    largest w over n frequencies spanning the band where w_B_z1100 > 0 is followed as the
    cut grows, and its zero is located in ln z (value column; grid columns: the band)."""
    global NU, E0
    nu = table.nu_Hz.to_numpy(); pos = np.flatnonzero(table.w_B_z1100.to_numpy() > 0)
    lo, hi = nu[max(pos[0] - 1, 0)], nu[min(pos[-1] + 1, nu.size - 1)]
    saved = NU, E0
    NU = np.geomspace(lo, hi, n); E0 = h*NU/EV
    try:
        tfB = future()['tau_f_B']
        def wmax(lz):
            p = past(cuts=(float(np.exp(lz)),), ztau=False)
            tp = [v for k_, v in p.items() if k_.startswith('tau_p_')][0]
            return np.max(np.tanh(0.5*(tfB - tp)))
        grid = np.log(np.geomspace(1e4, 1e6, 41))
        vals = [wmax(g) for g in grid[:2]]
        i = 1
        while vals[-1] > 0:
            i += 1; vals.append(wmax(grid[i]))
        assert vals[0] > 0, 'w_B already <= 0 at a cut of 1e4'
        zc = float(np.exp(brentq(wmax, grid[i - 1], grid[i], xtol=1e-7)))
    finally:
        NU, E0 = saved
    return dict(quantity='largest past cut with w_B > 0', grid_left_Hz=lo, grid_right_Hz=hi,
                nu_Hz=np.nan, E_eV=np.nan, value=zc)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=str(ROOT/'data'/'cosmic_opacity_P4.csv'))
    ap.add_argument('--edges-out', default=str(ROOT/'data'/'cosmic_opacity_P4_edges.csv'))
    a = ap.parse_args()
    t = build()
    t.to_csv(a.out, index=False, float_format='%.17g')
    print('wrote', a.out)
    edges(t).to_csv(a.edges_out, index=False, float_format='%.10g')
    print('wrote', a.edges_out)
