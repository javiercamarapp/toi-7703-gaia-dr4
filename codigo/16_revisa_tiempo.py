"""Comprueba con la posicion de la Tierra que obs_time_rv son dias desde BJD 2455197.5: Gaia (L2) debe tener el retraso de luz y la velocidad que trae el archivo."""
import csv,numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel,SkyCoord,solar_system_ephemeris
R=list(csv.DictReader(open('datos/gaia/gaia_velocidades_TOI-7703.csv'))); g=lambda k:np.array([float(r[k]) for r in R]); t,vb,tb=g('obs_time_rv'),g('rad_vel_bary_corr'),g('obs_time_bary_corr')*1e-9
n=SkyCoord(47.7706181,-29.7579223,unit='deg').cartesian.xyz.value
def mod(t0):
    p,v=get_body_barycentric_posvel('earth',Time(t+t0,format='jd',scale='tcb')); s=get_body_barycentric_posvel('sun',Time(t+t0,format='jd',scale='tcb'))[0]
    r=p.xyz.to_value('km'); h=r-s.xyz.to_value('km'); u=h/np.linalg.norm(h,axis=0); r=r+1.5e6*u; w=v.xyz.to_value('km/s'); w=w*1.01
    return n@r/299792.458,n@w
for t0 in(2455197.5,2455197.0,2455198.5,2455200.5,2456863.94,2457000,2457389.0):
    a,b=mod(t0); print(t0,'retraso: archivo-modelo media %.2f s, dispersion %.2f s | velocidad: dispersion %.3f km/s, pendiente %.3f'%((tb-a).mean(),(tb-a).std(),(vb-b).std(),np.polyfit(b,vb,1)[0]))
o=[]
from scipy.optimize import minimize_scalar
f=lambda d:(tb-mod(2455197.5+d)[0]).std(); r=minimize_scalar(f,bounds=(-3,3),method='bounded'); print('mejor desfase de fecha: %.3f d (dispersion %.2f s)'%(r.x,r.fun)); print('fechas',Time([t.min()+2455197.5,t.max()+2455197.5],format='jd').iso)
