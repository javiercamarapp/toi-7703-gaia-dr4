"""Curvas de luz TESS: transitos pares contra impares, segundo eclipse y corrimiento del centro de luz.
Uso real: python3 03_transitos.py --npz curva.npz --P 2.1523 --T0 .. --dur 2.0   (npz: t,f,[cx,cy] flujo normalizado)
Prueba:   python3 03_transitos.py --simula"""
import argparse, numpy as np
def fase(t,T0,P): return (t-T0+P/2)%P-P/2
def prof(t,f,T0,P,dur,sel=None,ntotal=False):
    """profundidad por transito: mediana dentro (nucleo) menos recta local fuera; devuelve una por evento"""
    n=np.round((t-T0)/P).astype(int); d=dur/24; out=[]
    for k in np.unique(n):
        m=n==k; x=t[m]-T0-k*P; y=f[m]; i=abs(x)<.30*d; o=(abs(x)>.75*d)&(abs(x)<2.5*d)
        if i.sum()<3 or (x[o]<0).sum()<4 or (x[o]>0).sum()<4: continue
        c=np.polyfit(x[o],y[o],1); r=y-np.polyval(c,x); s=1.4826*np.median(abs(r[o]-np.median(r[o])))
        out.append((k,-np.mean(r[i]),s*np.sqrt(1/i.sum()+1/o.sum())))
    return np.array(out).reshape(-1,3)
def media(a):
    # la dispersion entre eventos manda si supera el error formal
    w=1/a[:,2]**2; m=(w*a[:,1]).sum()/w.sum(); e=w.sum()**-.5; c=((a[:,1]-m)**2*w).sum()/max(len(a)-1,1); return m,e*max(1,c**.5)
def analiza(t,f,P,T0,dur,cx=None,cy=None):
    a=prof(t,f,T0,P,dur); R={'eventos':len(a),'prof_ppt':1e3*media(a)[0]}
    p,i=a[a[:,0]%2==0],a[a[:,0]%2==1]
    if len(p)>1 and len(i)>1:
        mp,ep=media(p);mi,ei=media(i); R.update(par=1e3*mp,impar=1e3*mi,dif_sigma=(mp-mi)/np.hypot(ep,ei))
    # segundo eclipse: fase 0.5, contra control en otras fases
    b=prof(t,f,T0+P/2,P,dur); m,e=media(b); ctl=[media(prof(t,f,T0+q*P,P,dur)) for q in np.r_[np.linspace(.12,.42,10),np.linspace(.58,.88,10)]]
    ec=np.std([c[0] for c in ctl]); R.update(sec_ppt=1e3*m,sec_sigma=(m-np.median([c[0] for c in ctl]))/max(e,ec),sec_lim3s_ppt=1e3*(max(m,0)+3*max(e,ec)))
    if cx is not None:
        for n,c in (('cx',cx),('cy',cy)):
            q=prof(t,c,T0,P,dur); m,e=media(q); R[f'{n}_mpix']=-1e3*m; R[f'{n}_sigma']=-m/e
    return R
def trap(x,d,dur,ing): 
    x=abs(x)*24; return d*np.clip((dur/2-x)/ing,0,1)
def simula(tipo,rng,P=2.1523,dep=.0248,dur=2.,sig=.0015,sect=3):
    """tipo: planeta | binaria2P (eclipses de 25 y 24 ppt en el doble) | binaria (secundario debil) | mezcla (vecina a 0.3 pix)"""
    t=np.concatenate([s+np.r_[np.arange(0,12,1/48),np.arange(13.5,25.5,1/48)] for s in (0,27,700)][:sect]); T0=.7
    f=1-0*t; n=np.round((t-T0)/P); x=fase(t,T0,P)
    d=dep if tipo!='binaria2P' else np.where(n%2==0,.0255,.0235)
    e=trap(x,d,dur,.45); f=f-e
    if tipo=='binaria': f-=trap(fase(t,T0+P/2,P),.003,dur,.45)
    red=np.cumsum(rng.normal(0,.00012,len(t))); red-=np.convolve(red,np.ones(97)/97,'same')
    f=f+rng.normal(0,sig,len(t))+red
    cx=100+rng.normal(0,.0015,len(t))+(0.3*e if tipo=='mezcla' else 0); cy=50+rng.normal(0,.0015,len(t)); return t,f,cx,cy,P,T0,dur
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--npz');[a.add_argument('--'+k,type=float) for k in('P','T0','dur')];a.add_argument('--simula',action='store_true');a=a.parse_args()
    if a.simula:
        rng=np.random.default_rng(5); print('fraccion de 150 simulaciones con senal a mas de 3 sigma')
        for tipo in ('planeta','binaria2P','binaria','mezcla'):
            R=[]
            for _ in range(150):
                t,f,cx,cy,P,T0,dur=simula(tipo,rng); R.append(analiza(t,f,P,T0,dur,cx,cy))
            print(f"{tipo:10s} pares/impares {np.mean([abs(r['dif_sigma'])>3 for r in R]):.2f}  secundario {np.mean([r['sec_sigma']>3 for r in R]):.2f}  centro {np.mean([max(abs(r['cx_sigma']),abs(r['cy_sigma']))>3 for r in R]):.2f}  prof {np.median([r['prof_ppt'] for r in R]):.1f} ppt")
    else:
        z=np.load(a.npz); g=lambda k:z[k] if k in z else None; print(analiza(z['t'],z['f'],a.P,a.T0,a.dur,g('cx'),g('cy')))
