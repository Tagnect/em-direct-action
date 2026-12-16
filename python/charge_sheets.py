#!/usr/bin/env python3
"""Table 5.18 (Section 2.12): time refraction with charge sheets in one dimension.
Original program of the work, generalised to a step h = dx = dt (h = 1 is the original run).
The field on each sheet is the sum of the retarded fields of all sheets, computed with the
equivalent O(N) right/left running sums. Probe source sheet at x = 0 (vacuum), Drude medium
for x >= 150, units c = dx = dt = 1 at h = 1. Requires numpy.
"""
import numpy as np


def simulate(h, tau_pump, ts, reads, L=3200., med0=150., n0=200., sig=60.,
             w1=2*np.pi/40, wp1=0.06, wp2=0.10):
    N = int(round(L/h)); m0 = int(round(med0/h)); nsteps = int(round(max(reads)/h))
    tgrid = np.arange(nsteps+1)*h
    # pump intensity: Gaussian of 1/e half-width tau_pump centred at ts (sudden switch if 0)
    Ip = np.exp(-((tgrid-ts)/tau_pump)**2) if tau_pump > 0 else (np.abs(tgrid-ts) < h/2).astype(float)
    wp2_t = (wp1**2 + (wp2**2-wp1**2)*np.cumsum(Ip)/Ip.sum())*h*h
    K = np.zeros(N); R = np.zeros(N); Lr = np.zeros(N); E = np.zeros(N)
    med = np.arange(N) >= m0
    W = 0.; a_old = wp2_t[0]; out = {}
    readn = {int(round(t/h)): t for t in reads}
    for n in range(1, nsteps+1):
        a = wp2_t[n]
        W += np.sum(K[med]**2)/2*(1/a - 1/a_old); a_old = a      # work of the omega_p change
        A = -0.5*(np.concatenate([[0.0], R[:-1]]) + np.concatenate([Lr[1:], [0.0]]))
        Kn = np.zeros(N); Kn[0] = np.sin(w1*n*h)*np.exp(-((n*h-n0)/sig)**2)
        Kn[med] = (K[med] + 0.5*a*(E[med] + A[med]))/(1 + a/4)    # mean of the field at both ends
        R = np.concatenate([[0.0], R[:-1]]) + Kn; Lr = np.concatenate([Lr[1:], [0.0]]) + Kn
        K = Kn; E = A - 0.5*K; B = -0.5*(R - Lr)
        if n in readn:
            out[readn[n]] = (np.sum(np.where(med, 0.5*(E**2+B**2) + K**2/(2*a), 0.0)), W)
    return out


if __name__ == '__main__':
    print('h, case, U_after/U_before, work/U_before, balance residual')
    for h in (1., .5, .25):
        o = simulate(h, 0., 700., (500., 1000.))
        (U0, W0), (U1, W1) = o[500.], o[1000.]
        print(h, 'sudden', U1/U0, (W1-W0)/U0, (U1-U0-(W1-W0))/U0)
        o = simulate(h, 150., 1000., (550., 1300., 1600.))
        U0, W0 = o[550.]
        for tr in (1300., 1600.):
            U1, W1 = o[tr]
            print(h, 'gradual, read %d after' % (tr-1000), U1/U0, (W1-W0)/U0, (U1-U0-(W1-W0))/U0)
