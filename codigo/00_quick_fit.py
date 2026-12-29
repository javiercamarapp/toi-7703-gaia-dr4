# TOI-7703.01: upper limit on the companion mass from Gaia DR4 epoch velocities.
# usage: python3 fit.py gaia_velocities.csv
import csv, sys, numpy as np
P, T0 = 2.1523213, 3934.3192            # days, BJD(TDB) - 2457000, from the TESS transits
R = list(csv.DictReader(open(sys.argv[1])))
g = lambda k: np.array([float(r[k]) for r in R])
ok = g('rv_invalid_reason') == 0
jd = g('obs_time_rv') + 2455197.5                      # BJD(TCB)
t = (jd - 1.550519768e-8*(jd - 2443144.5003725) - 2457000)[ok]      # to TDB
v, e = g('radial_velocity')[ok], g('radial_velocity_error')[ok]
x, w = -np.sin(2*np.pi*(t - T0)/P), 1/e**2             # circular orbit, phase fixed
A = np.c_[np.ones_like(x), x]
C = np.linalg.inv(A.T @ (A*w[:, None])); zero, K = C @ (A.T @ (w*v)); sK = C[1, 1]**.5
chi2 = (w*(v - zero - K*x)**2).sum()
print(f'{len(t)} velocities, K = {K:.3f} +/- {sK:.3f} km/s, chi2 = {chi2:.1f}')
k = np.linspace(0, 4, 8001); p = np.exp(-.5*((k - K)/sK)**2); c = np.cumsum(p)/p.sum()
for ms in (.70, .76, .85, .90):                        # stellar mass, solar masses
    kj = 28.4329e-3*(P/365.25)**(-1/3)*ms**(-2/3)      # km/s per Jupiter mass, edge-on
    print(ms, 'Msun:', *(f'{np.interp(q, c, k)/kj:.1f} MJup ({100*q:.2f} %)' for q in (.95, .9973)))
