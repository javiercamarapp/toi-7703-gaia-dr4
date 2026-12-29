"""Podria ser una estrella minima (80 a 120 MJ, ~1.1 RJ)? Se inyecta la senal completa en la luz BRUTA (SAP) antes de quitar tendencias y se compara con lo medido."""
import importlib.util,sys,numpy as np
s=importlib.util.spec_from_file_location('m7','codigo/07_fase_masa.py'); m7=importlib.util.module_from_spec(s); s.loader.exec_module(m7); m6=m7.m6
from astropy.io import fits
P,T0=m7.P,m7.T0; COL='SAP_FLUX'; INY=None
def lee(p):
    with fits.open(p) as h:
        d=h[1].data; t=np.array(d['TIME'],float); f=np.array(d[COL],float); q=d['QUALITY']; s=h[0].header['SECTOR']; m=np.isfinite(t)&np.isfinite(f)&(q==0)
        c=round(np.nanmedian(np.diff(t))*1440); t,f=t[m],f[m]/np.median(f[m])
        if INY is not None: f=f*(1+INY(t))
        return s,t,f,c
m6.lee=lee
beta=4*.95*m7.np.float64(28.4329*(P/365.25)**(-1/3)*.76**(-2/3))/2.998e8*1e6; eps=1.35*(9.543e-4/.76)*8.69**-3*1e6
def modelo(mj,sec): 
    def g(t):
        ph=2*np.pi*(t-T0)/P; x=(t-T0-P/2+P/2)%P-P/2; return (beta*mj*np.sin(ph)-eps*mj*np.cos(2*ph)-sec*(abs(x)<.044))*1e-6
    return g
def mide(ctl=False):
    Q=m7.prep(m7.tramos())
    # las ventanas del segundo eclipse salen del ajuste de fase
    H=[(s,t[k],f[k],V[k],w[k],sg) for s,t,f,V,w,sg in Q for k in [abs((t-T0)%P-P/2)>.055]]; a,_=m7.ajusta(H,P); C=None
    if ctl:
        c=np.array([m7.ajusta(H,p)[0] for p in np.r_[np.linspace(1.7,2.08,80),np.linspace(2.23,2.65,80)]]); C=np.cov(c.T)
    N=D=0; 
    for s,t,f,V,w,sg in Q:
        q=np.linalg.lstsq(V*w[:,None],f*w,rcond=None)[0]; r=f-V@q; x=(t-T0)%P-P/2; i=abs(x)<.040; o=(abs(x)>.055)&(abs(x)<.25); W=w**2
        if i.sum() and o.sum(): v=1/W[i].sum()+1/W[o].sum(); N+=((r[o]*W[o]).sum()/W[o].sum()-(r[i]*W[i]).sum()/W[i].sum())/v; D+=1/v
    return a,C,N/D*1e6
if __name__=='__main__':
    print(f'Doppler {beta:.2f} y elipsoidal {eps:.2f} ppm por MJ')
    for COL in('SAP_FLUX','PDCSAP_FLUX'):
        INY=None; a,C,sec=mide(True); e=np.sqrt(np.diag(C)); print(COL,'medido Doppler %.0f±%.0f, reflexion %.0f±%.0f, sen2 %.0f±%.0f, elipsoidal(-cos2) %.0f±%.0f ppm; segundo eclipse %.0f'%(a[0],e[0],a[1],e[1],a[2],e[2],-a[3],e[3],sec))
        for mj,z in((80,300),(100,700),(120,1500)):
            INY=modelo(mj,z); b,_,sb=mide(); g=(b-a)[[0,3]]; d=np.array([a[0]-g[0],a[3]-g[1]]); I=np.linalg.inv(C[np.ix_([0,3],[0,3])]); x2=d@I@d; x0=a[[0,3]]@I@a[[0,3]]
            print(f'  {mj} MJ: se recupera Doppler {g[0]:.0f} de {beta*mj:.0f}, elipsoidal {-g[1]:.0f} de {eps*mj:.0f}, eclipse {sb-sec:.0f} de {z}; ambas contra lo medido chi2={x2:.1f} (sin masa {x0:.1f}) -> {np.sqrt(max(0,x2)):.1f} sigma; solo Doppler {(g[0]-a[0])/e[0]:.1f}, solo elipsoidal {(-g[1]+a[3])/e[3]:.1f}')
        INY=None
        # peor caso: Doppler 20 % menor y elipsoidal 25 % menor
        g=np.array([beta*80*.8,-eps*80*.75]); d=a[[0,3]]-g; print('  80 MJ con coeficientes pesimistas:',round(float(np.sqrt(d@I@d)),1),'sigma')
