"""Curva de fase de TOI-7703: seno/coseno a P y P/2 (Doppler, elipsoidal, reflexion) y segundo eclipse en cualquier fase.
La incertidumbre sale de repetir el ajuste en muchos periodos de control donde no hay nada. Se prueba inyectando senales."""
import importlib.util,sys,numpy as np
s=importlib.util.spec_from_file_location('m','codigo/06_forma_y_fase.py'); m6=importlib.util.module_from_spec(s); s.loader.exec_module(m6)
P,T0=2.1523213,3934.3192
def tramos():
    B=[]
    for p in m6.A:
        s,t,f,c=m6.lee(p); w=1/48.; b=np.floor(t/w); u,i,n=np.unique(b,return_inverse=True,return_counts=True)
        tt=np.bincount(i,t)/n; ff=np.bincount(i,f)/n; e=1/np.sqrt(n*c)
        ph=(tt-T0+P/2)%P-P/2; ok=abs(ph)>.065
        if s==4: ok&=(tt>0)
        tt,ff,e=tt[ok],ff[ok],e[ok]
        cort=np.flatnonzero(np.diff(tt)>.8)+1
        for a,bb,ee in zip(np.split(tt,cort),np.split(ff,cort),np.split(e,cort)):
            # fuera los bordes de cada tramo (luz dispersa y asentamiento)
            g=(a>a[0]+.3)&(a<a[-1]-.3)
            if g.sum()>60 and a[-1]-a[0]>4: B.append((s,a[g],bb[g]/np.median(bb[g]),ee[g]))
    return B
def grado(t): return 2+int((t[-1]-t[0])/3.)   # polinomio con escala ~3 d
def prep(B):
    out=[]
    for s,t,f,e in B:
        x=2*(t-t[0])/(t[-1]-t[0])-1; V=np.polynomial.legendre.legvander(x,grado(t)); w=np.median(e)/e
        k=np.ones(len(t),bool)
        for _ in range(6):
            q=np.linalg.lstsq(V[k]*w[k,None],f[k]*w[k],rcond=None)[0]; r=f-V@q; sg=1.4826*np.median(abs(r[k])); k=abs(r)<4*sg
        out.append((s,t[k],f[k],V[k],w[k]/sg,sg))
    return out
def ajusta(Q,per,extra=0,harm=(1,2)):
    N=0;b=0
    for s,t,f,V,w,sg in Q:
        ph=2*np.pi*(t-T0)/per; H=np.column_stack([g(h*ph) for h in harm for g in (np.sin,np.cos)]); O,_=np.linalg.qr(V*w[:,None])
        y=f*w; y=y-O@(O.T@y); G=H*w[:,None]; G=G-O@(O.T@G); N=N+G.T@G; b=b+G.T@y
    return np.linalg.solve(N,b)*1e6,np.sqrt(np.diag(np.linalg.inv(N)))*1e6
if __name__=='__main__':
    B=tramos(); Q=prep(B); print('tramos',[(s,round(t[-1]-t[0],1),round(sg*1e6)) for s,t,f,V,w,sg in Q],'dias, ruido ppm/30min')
    a,e=ajusta(Q,P); ctl=np.array([ajusta(Q,p)[0] for p in np.r_[np.linspace(1.75,2.08,60),np.linspace(2.23,2.6,60)]]); se=ctl.std(0)
    nom=['Doppler sen1','reflexion cos1','sen2','elipsoidal cos2']
    for n,x,y,z in zip(nom,a,e,se): print(f'  {n:16s} {x:7.1f} ppm  formal {y:.1f}  control {z:.1f}')
    # por mitades de datos
    for nm,sel in (('4,31,97',(4,31,97)),('105-108',(105,106,107,108))):
        print('  solo sectores',nm,np.round(ajusta([q for q in Q if q[0] in sel],P)[0],1))
    # inyeccion: recupera senal?
    I=[(s,t,f*(1+150e-6*np.sin(2*np.pi*(t-T0)/P)-150e-6*np.cos(4*np.pi*(t-T0)/P)),V,w,sg) for s,t,f,V,w,sg in Q]; print('  inyectando 150 y -150:',np.round(ajusta(I,P)[0]-a,1))
    # masa: K=, beaming 4*abeam*K/c ; elipsoidal
    Ms,Rs,ar=.76,.78,8.69; c=2.998e8; ab=0.95
    KJ=203.*(P/1)**(-1/3)*Ms**(-2/3)*1.0*1.0
    KJ=28.4329*(P/365.25)**(-1/3)*Ms**(-2/3)
    print(f'  K por masa de Jupiter {KJ:.0f} m/s; Doppler {4*ab*KJ/c*1e6:.2f} ppm por MJ; elipsoidal {1.35*(9.543e-4/Ms)*ar**-3*1e6:.2f} ppm por MJ')
    # segundo eclipse en cualquier fase
    R=[]
    for s,t,f,V,w,sg in Q:
        q=np.linalg.lstsq(V*w[:,None],f*w,rcond=None)[0]; R.append((t,f-V@q,w))
    t=np.concatenate([r[0] for r in R]); r=np.concatenate([x[1] for x in R]); w=np.concatenate([x[2] for x in R])
    fs=np.linspace(.08,.92,106); D=[]
    for q in fs:
        x=(t-T0-q*P+P/2)%P-P/2; i=abs(x)<.040; o=(abs(x)>.055)&(abs(x)<.25)&(abs((t-T0+P/2)%P-P/2)>.065); W=w**2; D.append(((r[o]*W[o]).sum()/W[o].sum()-(r[i]*W[i]).sum()/W[i].sum())*1e6)
    D=np.array(D); j=abs(fs-.5).argmin(); sd=np.std(D[abs(fs-.5)>.05]); print(f'  segundo eclipse en 0.5: {D[j]:.0f} ± {sd:.0f} ppm; mayor en cualquier fase {D.max():.0f} en {fs[D.argmax()]:.2f}, minimo {D.min():.0f}')
    # temperatura maxima
    k2=.1440**2
    from numpy import exp
    lam=np.linspace(.6,1.0,81); Bl=lambda T:(1/lam**4/(exp(14388/(lam*T))-1)).mean()
    for lim in (max(D[j],0)+2*sd,max(D[j],0)+3*sd):
        T=np.arange(1000,4000,5); d=np.array([k2*Bl(x)/Bl(4737) for x in T])*1e6; print(f'  limite {lim:.0f} ppm -> T < {T[d<lim].max()} K (cuerpo negro)')
    print('  una estrella de 0.10 Msol (2800 K) daria',round(k2*Bl(2800)/Bl(4737)*1e6),'ppm; de 0.085 Msol (2400 K)',round(k2*Bl(2400)/Bl(4737)*1e6))
    # variabilidad larga
    for s,t,f,e in B: print('  sector',s,'dispersion lenta %.2f ppt'%(np.std([np.median(f[(t>=a)&(t<a+.5)]) for a in np.arange(t[0],t[-1]-.5,.5) if ((t>=a)&(t<a+.5)).sum()>3])*1e3))
