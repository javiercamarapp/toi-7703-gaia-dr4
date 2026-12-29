"""TOI-7703, segundo metodo independiente de 06/11: parte del flujo BRUTO de apertura (SAP), corrige luz vecina con CROWDSAP,
no usa modelo de transito para las profundidades (medianas) y usa un trapecio para la forma. Errores por la dispersion entre transitos."""
import glob,numpy as np
from astropy.io import fits
from scipy.optimize import least_squares
P,T0=2.1523213,3934.3192; D='datos/tess/'; rng=np.random.default_rng(7)
A=sorted(glob.glob(D+'*tess-spoc*.fits'))+sorted(glob.glob(D+'tess2*_lc.fits'))
def eventos(col='SAP_FLUX',crowd=True,fase=0.,grado=2,ala=.2,estricto=False):
    R=[]
    for p in A:
        with fits.open(p) as h:
            d=h[1].data; s=h[0].header['SECTOR']; cw=h[1].header['CROWDSAP']; t=np.array(d['TIME'],float); f=np.array(d[col],float); q=np.array(d['QUALITY']); bk=np.array(d['SAP_BKG'],float)
        m=np.isfinite(t)&np.isfinite(f)&(q==0); t,f=t[m],f[m]; cad=np.median(np.diff(t)); md=np.median(f)
        if crowd and col=='SAP_FLUX': f=f-(1-cw)*md
        n=np.round((t-T0)/P-fase)
        for k in np.unique(n):
            x=t-T0-(k+fase)*P; g=abs(x)<ala; x,y=x[g],f[g]; o=abs(x)>.055; dn=.045/cad
            if (abs(x)<.045).sum()<2*dn*.9: continue
            need=.7*(ala-.055)/cad if estricto else 4
            if (x[o]<0).sum()<need or (x[o]>0).sum()<need: continue
            for _ in range(2):
                c=np.polyfit(x[o],y[o],grado); r=y/np.polyval(c,x); sg=1.4826*np.median(abs(r[o]-1)); o=(abs(x)>.055)&(abs(r-1)<4*sg)
            i=abs(x)<.020; R.append(dict(s=s,n=int(k),cad=cad*1440,x=x,y=r,sg=sg,prof=1-r[i].mean(),e=sg/np.sqrt(i.sum())))
    return R
def med(R,sel=lambda r:True):
    v=np.array([(r['prof'],r['e']) for r in R if sel(r)]); w=1/v[:,1]**2; a=(v[:,0]*w).sum()/w.sum(); chi=((v[:,0]-a)**2*w).sum()/(len(v)-1); return a*100,w.sum()**-.5*max(1,chi)**.5*100,len(v),chi
def paridad(R,nm):
    a,b=med(R,lambda r:r['n']%2==0),med(R,lambda r:r['n']%2==1); d=a[0]-b[0]; s=np.hypot(a[1],b[1]); v=np.array([r['prof'] for r in R]); n=np.array([r['n'] for r in R])%2; dd=abs(v[n==0].mean()-v[n==1].mean()); pp=np.mean([abs((lambda q:v[q==0].mean()-v[q==1].mean())(rng.permutation(n)))>=dd for _ in range(4000)])
    print(f'{nm:52s} pares {a[0]:.3f}±{a[1]:.3f} ({a[2]}) impares {b[0]:.3f}±{b[1]:.3f} ({b[2]}) dif {d:+.3f} = {abs(d)/s:.1f} sigma, p barajando {pp:.2f}')
if __name__=='__main__':
    R=eventos(); print('transitos por sector',{s:sum(r['s']==s for r in R) for s in sorted({r['s'] for r in R})},'total',len(R))
    paridad(R,'SAP bruto, todos los sectores'); nuevos=lambda L:[r for r in L if r['s']>=97]; paridad(nuevos(R),'SAP bruto, solo 97 y 105-108')
    E=eventos(estricto=True); print('con alas exigentes',len(E),'; solo 97 y 105-108:',len(nuevos(E))); paridad(nuevos(E),'SAP, seleccion como la figura (alas llenas, 97+)')
    Q=eventos('PDCSAP_FLUX',ala=.199); paridad(Q,'PDCSAP, todos'); L=eventos(grado=1); paridad(L,'SAP con recta'); L=eventos(grado=3); paridad(L,'SAP con cubica')
    print('profundidad por sector (%)',{s:tuple(np.round(med(R,lambda r:r['s']==s)[:2],3)) for s in sorted({r['s'] for r in R})})
    for fz in(.5,.25,.75):
        v=med(eventos(fase=fz)); print(f'segundo eclipse fase {fz}: {v[0]*1e4:.0f} ± {v[1]*1e4:.0f} ppm ({v[2]} ventanas)')
    # tamano de la apertura (QLP, sectores 4 y 31)
    for p in sorted(glob.glob(D+'*qlp*.fits')):
        with fits.open(p) as h: d=h[1].data; t=np.array(d['TIME'],float); q=np.array(d['QUALITY']); F={c:np.array(d[c],float) for c in('KSPSAP_FLUX_SML','KSPSAP_FLUX','KSPSAP_FLUX_LAG')}; s=h[0].header['SECTOR']
        x=(t-T0+P/2)%P-P/2; o=[]
        for c,f in F.items(): m=(q==0)&np.isfinite(f); i=m&(abs(x)<.024); u=m&(abs(x)>.06)&(abs(x)<.25); o.append(f'{c[12:] or "med"} {100*(1-np.median(f[i])/np.median(f[u])):.2f}±{100*1.25*np.std(f[i])/i.sum()**.5:.2f}')
        print('QLP sector',s,'profundidad por apertura chica/media/grande (%):',o)
    # forma con trapecio, solo 2 min: que tan grande puede ser el objeto si hubiera luz ajena
    G=[r for r in R if r['cad']<5]; x=np.concatenate([r['x'] for r in G]); y=np.concatenate([r['y'] for r in G]); e=np.concatenate([0*r['x']+r['sg'] for r in G]); b=np.round(x/(2/1440)); u,i=np.unique(b,return_inverse=True); W=np.bincount(i,1/e**2); X=np.bincount(i,x/e**2)/W; Y=np.bincount(i,y/e**2)/W; S=W**-.5
    def trap(p,X):  # T total, T plano, profundidad, curvatura del fondo (oscurecimiento), centro
        T,F,d,c,t=p; z=abs(X-t); f=np.clip((T/2-z)/(T/2-F/2),0,1); return 1-d*f*(1-c*np.clip(z/(F/2),0,1)**2)
    fu=lambda p:(Y-trap(p,X))/S; o=least_squares(fu,[.095,.07,.024,.15,0],x_scale=[.01,.01,.01,.1,.001]); C=np.linalg.inv(o.jac.T@o.jac)*max(1,2*o.cost/(len(X)-5))
    s=rng.multivariate_normal(o.x,C,20000); f=s[:,1]/s[:,0]; k=(1-f)/(1+f); print('trapecio: total %.2f h, plano %.2f h, fondo %.3f %%, chi2/n %.2f'%(o.x[0]*24,o.x[1]*24,o.x[2]*100,2*o.cost/len(X))); print('k maximo geometrico (sin suponer brillo): %.3f, 3 sigma < %.3f'%(np.median(k),np.percentile(k,99.87)))
    kk=np.percentile(k,99.87); print('luz minima de la estrella eclipsada (3 sigma) ~ %.2f'%((o.x[2]/1.18)/kk**2))
