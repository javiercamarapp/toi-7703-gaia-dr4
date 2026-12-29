import importlib.util,csv,numpy as np
s=importlib.util.spec_from_file_location('m','codigo/10_fase_7703.py'); m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
R=list(csv.DictReader(open('datos/gaia/gaia_velocidades_TOI-7703.csv'))); g=lambda k:np.array([float(r[k]) for r in R]); ok=g('rv_invalid_reason')==0
jd=g('obs_time_rv')+2455197.5; t=(jd-1.550519768e-8*(jd-2443144.5003725)-2457000)[ok]; v,e=g('radial_velocity')[ok],g('radial_velocity_error')[ok]
k=np.linspace(0,3,1501)
for P,b in((m.P,0),(2*m.P,1)):
    x=-np.sin(2*np.pi*(t-m.T0)/P)
    for modo in 'sf':
        L=np.array([m.ll(x,v,e,q,modo)[0] for q in k]); 
        if b: L=np.logaddexp(L,[m.ll(-x,v,e,q,modo)[0] for q in k])
        p=np.exp(L-L.max()); c=np.cumsum(p)/p.sum(); u=[np.interp(q,c,k) for q in(.95,.9973)]; print(P,modo,'K<%.3f <%.3f'%tuple(u),{M:tuple(round(q/m.K1(P,M),1) for q in u) for M in(.7,.76,.85,.9)})
