# Figure: Gaia DR4 velocities of TOI-7703 folded on the TESS period. usage: python3 figure.py gaia_velocities.csv out.png
import csv, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P, T0, MS = 2.1523213, 3934.3192, 0.76
R = list(csv.DictReader(open(sys.argv[1]))); g = lambda k: np.array([float(r[k]) for r in R])
ok = g('rv_invalid_reason') == 0; jd = g('obs_time_rv') + 2455197.5
t = (jd - 1.550519768e-8*(jd - 2443144.5003725) - 2457000)[ok]; v, e = g('radial_velocity')[ok], g('radial_velocity_error')[ok]
ph = ((t - T0)/P) % 1; x, w = -np.sin(2*np.pi*ph), 1/e**2
A = np.c_[np.ones_like(x), x]; z, K = np.linalg.solve(A.T@(A*w[:, None]), A.T@(w*v)); v = v - z
MJ = 1/1047.57; Kc = lambda m: 28.4329*(m)*(P/365.25)**(-1/3)*(MS + m*MJ)**(-2/3)/1000
print('K star 80 MJup = %.1f km/s, 4 MJup = %.2f km/s' % (Kc(80), Kc(4)))
BG, INK, MUT, STAR, OBS = '#1a1a19', '#ffffff', '#b8b6ae', '#d95926', '#3987e5'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'text.color': INK, 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': MUT})
f, a = plt.subplots(figsize=(16, 9), dpi=100, facecolor=BG); a.set_facecolor(BG); f.subplots_adjust(.075, .13, .965, .77)
q = np.linspace(0, 1, 400); a.axhline(0, color='#55544f', lw=1)
a.plot(q, -Kc(80)*np.sin(2*np.pi*q), color=STAR, lw=4)
n = 8; b = (ph*n).astype(int)
for i in range(n):
    s = b == i; W = w[s].sum(); a.errorbar((i + .5)/n, (w[s]*v[s]).sum()/W, W**-.5, color=OBS, fmt='o', ms=15, lw=3)
a.set_xlim(0, 1); a.set_ylim(-18, 18); a.set_yticks([-15, -10, -5, 0, 5, 10, 15]); a.set_xticks([0, .25, .5, .75, 1])
a.set_xticklabels(['transit', '¼ orbit', '½', '¾', 'transit']); a.tick_params(labelsize=17, length=0); a.grid(axis='y', color='#33322f', lw=1); a.set_axisbelow(True)
for s in a.spines.values(): s.set_visible(False)
a.set_ylabel("Host star's velocity (km/s)", fontsize=18)
a.text(.79, 15.4, 'If it were the smallest possible star', fontsize=20, ha='center', color=INK)
a.text(.25, 3.0, 'What Gaia measured', fontsize=20, ha='center', color=INK)
f.text(.075, .905, 'Is TOI-7703.01 a star? Gaia sees no wobble.', fontsize=34, weight='bold')
f.text(.075, .84, f'88 Gaia DR4 velocities, averaged in {n} steps of its 2.15-day orbit. Mass limit: under about 4 Jupiters (95%).', fontsize=18.5, color=MUT)
f.text(.075, .035, 'Planet candidate, not confirmed. Assumes a circular orbit and a 0.76 solar-mass host. Data: ESA/Gaia/DPAC, NASA TESS.', fontsize=14.5, color=MUT)
f.savefig(sys.argv[2], facecolor=BG)
