"""TOI-7703: masa con las velocidades por visita de Gaia, con la fase FIJA por los transitos de TESS.
REGLAS FIJADAS ANTES DE VER LOS DATOS (29 dic 2026):
 1. Entran las visitas con rv_invalid_reason==0 (si la columna existe) y error finito > 0.
 2. Fuera las que se alejan de la mediana mas de 5 veces hypot(error, MAD*1.4826). Una sola pasada.
 3. Modelo v = g - K sin(2pi (t-T0)/P). g libre (absorbe el punto cero). Orbita circular.
 4. Ruido: a) hypot(error, s) con s libre; b) error*f con f libre. Se reporta el limite mas holgado de los dos.
 5. P=2.152321, T0=3934.3192 (BJD_TDB-2457000). A 2P el signo de K es libre (no se sabe cual estrella tapa a cual).
 6. Deteccion solo si p por barajado < 0.0027 a P. Si no, limite superior de una cola, 95 % y 3 sigma, con K>=0.
Uso: python3 10_fase_7703.py gaia.csv [source_id]   |   --simula
El tiempo obs_time_rv es BJD(TCB)-2455197.5; se pasa a TDB."""
import sys,numpy as np
from scipy.optimize import minimize_scalar,brentq
P,T0,M,eM=2.1523213,3934.3192,.76,.09
sP,sT=1.0e-6,3e-4
def K1(per,m=M): return 28.4329*(per/365.25)**(-1/3)*m**(-2/3)/1e3   # km/s por masa de Jupiter, de canto
def ll(x,rv,e,K,modo):
    def f(u):
        w=1/(e**2+np.exp(2*u)) if modo=='s' else np.exp(-2*u)/e**2
        if K is None: A=np.c_[np.ones_like(x),x]; C=np.linalg.inv(A.T@(A*w[:,None])); p=C@(A.T@(w*rv)); r=rv-A@p; o=(p[1],C[1,1]**.5)
        else: y=rv-K*x; r=y-(w*y).sum()/w.sum(); o=(K,0)
        return -.5*(w*r*r).sum()+.5*np.log(w).sum(),*o,np.exp(u)
    b=(-6,3) if modo=='s' else (-1.5,1.5); o=minimize_scalar(lambda u:-f(u)[0],bounds=b,method='bounded',options=dict(xatol=1e-3)); return f(o.x)
def limite(x,rv,e,modo,nsig):
    L,K,s,_=ll(x,rv,e,None,modo); k0=max(K,0.); L0=L if K>=0 else ll(x,rv,e,0.,modo)[0]
    g=lambda k:2*(L0-ll(x,rv,e,k,modo)[0])-nsig**2
    h=k0+nsig*s
    while g(h)<0: h+=s
    return brentq(g,k0,h,xtol=1e-3)
def analiza(t,rv,e,per,bilateral=False,nperm=1000,rng=np.random.default_rng(1)):
    x=-np.sin(2*np.pi*(t-T0)/per); R={}
    for m in 'sf':
        L,K,s,j=ll(x,rv,e,None,m); 
        l=[max(limite(x,rv,e,m,n),limite(-x,rv,e,m,n) if bilateral else 0) for n in (1.645,3)]
        R[m]=dict(K=K,sK=s,ruido=j,K95=l[0],K3s=l[1])
    d=abs(R['f']['K']/R['f']['sK']); c=0
    for _ in range(nperm):
        i=rng.permutation(len(t)); L,K,s,_j=ll(x,rv[i],e[i],None,'f'); c+=(abs(K/s)>=d) if bilateral else (K/s>=R['f']['K']/R['f']['sK'])
    k=K1(per); R['p']=(c+1)/(nperm+1) if nperm else np.nan; R['MJ']=max(R['f']['K'],0)/k; R['eMJ']=R['f']['sK']/k; R['MJ95']=max(R[m]['K95'] for m in 'sf')/k; R['MJ3s']=max(R[m]['K3s'] for m in 'sf')/k; return R
def visitas(rng,n=88):
    """horario parecido al de Gaia: temporadas de pocas horas con visitas separadas 106.5 y 253.5 min, jul 2014 a ene 2020"""
    T=[]
    while len(T)<n:
        t=rng.uniform(-137.5+0,1870)-0; k=rng.integers(1,5); s=t
        for i in range(k): T.append(s); s+=(106.5 if i%2==0 else 253.5)/1440
    return np.sort(np.array(T[:n]))   # BJD-2457000: 6863 a 8869
def solo_dispersion(rv,ruido,per,rng,q,T=4000):
    ms=np.arange(1,60,1.); sd=rv.std(ddof=1); n=len(rv); pr=np.array([((K1(per)*m*np.sin(2*np.pi*rng.random((T,n)))+ruido*rng.standard_normal((T,n))).std(1,ddof=1)<=sd).mean() for m in ms]); return ms[np.argmax(pr<q)]
if __name__=='__main__':
    if sys.argv[1]=='--simula':
        rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 11); N=150
        print('88 visitas, error publicado 3.335 km/s. masa | K medido ± (MJ) | detecta | limite95 mediana (10-90) | cubre95 | limite3s | cubre3s')
        for per,bil in((P,0),(2*P,1)):
            for m in(0,1,3,5,8,13):
                O=[]
                for _ in range(N):
                    t=visitas(rng); e=3.335*rng.uniform(.75,1.3,88); r=20-K1(per)*m*np.sin(2*np.pi*(t-T0-rng.normal(0,sT)-(rng.normal(0,sP)*(t-T0)/P))/per)+rng.normal(0,e*.97)
                    a=analiza(t,r,e,per,bil,0); O.append((a['f']['K']/K1(per),a['eMJ'],a['f']['K']/a['f']['sK']>2.78,a['MJ95'],a['MJ3s']))
                O=np.array(O,float); print(f"P={per:.3f} {m:3d} | {np.median(O[:,0]):5.2f} ± {np.median(O[:,1]):.2f} (dispersion {O[:,0].std():.2f}) | {O[:,2].mean():.2f} | {np.median(O[:,3]):.1f} ({np.percentile(O[:,3],10):.1f}-{np.percentile(O[:,3],90):.1f}) | {(O[:,3]>=m).mean():.2f} | {np.median(O[:,4]):.1f} | {(O[:,4]>=m).mean():.2f}",flush=True)
    else:
        from astropy.table import Table
        g=Table.read(sys.argv[1],format='ascii.csv'); c={k.lower().split('.')[-1]:k for k in g.colnames}; q=lambda k:np.ma.filled(np.ma.array(g[c[k]]).astype(float),np.nan)
        m=np.ones(len(g),bool)
        if 'source_id' in c: sid=np.array([str(x) for x in g[c['source_id']]]); m=sid==(sys.argv[2] if len(sys.argv)>2 else '5059239035357006336')
        jd=q('obs_time_rv')+2455197.5; jd-=1.550519768e-8*(jd-2443144.5003725); t=jd-2457000; rv,e=q('radial_velocity'),q('radial_velocity_error'); ok=m&np.isfinite(t+rv+e)&(e>0)
        if 'rv_invalid_reason' in c: ok&=q('rv_invalid_reason')==0
        print('filas de la estrella',m.sum(),'validas',ok.sum()); t,rv,e=t[ok],rv[ok],e[ok]; md=np.median(rv); mad=1.4826*np.median(abs(rv-md)); o=abs(rv-md)>5*np.hypot(e,mad); print('atipicas fuera:',[(round(a,1),round(b,1)) for a,b in zip(t[o],rv[o])]); t,rv,e=t[~o],rv[~o],e[~o]
        assert -200<t.min() and t.max()<1950,('tiempos fuera de jul 2014 - ene 2020',t.min(),t.max())
        print(f'n={len(t)} fechas {t.min():.0f} a {t.max():.0f}  dispersion {rv.std(ddof=1):.3f} error medio {e.mean():.3f}'); 
        for per,b in((P,False),(2*P,True)):
            a=analiza(t,rv,e,per,b,3000); print(f"P={per:.4f}: masa {a['MJ']:.1f} ± {a['eMJ']:.1f} MJ (K={a['f']['K']:.3f}±{a['f']['sK']:.3f} km/s) p={a['p']:.4f}  <{a['MJ95']:.1f} (95 %)  <{a['MJ3s']:.1f} (3 sigma); con la masa estelar 1 sigma mas alta: {a['MJ3s']*((M+eM)/M)**(2/3):.1f}"); print('   ',a['s'],a['f'])
        rng=np.random.default_rng(5); ps=np.r_[np.linspace(1.6,2.12,150),np.linspace(2.19,2.9,150)]; z=[(lambda q:q[1]/q[2])(ll(-np.sin(2*np.pi*(t-T0)/p),rv,e,None,'f')) for p in ps]; print('control: K/sK en 300 periodos ajenos, dispersion',round(np.std(z),2),'(debe rondar 1)')
        for mi in(0,3,5,8,13):
            v=[]
            for _ in range(200): i=rng.permutation(len(t)); v.append(ll(-np.sin(2*np.pi*(t-T0)/P),rv[i]-K1(P)*mi*np.sin(2*np.pi*(t-T0)/P),e[i],None,'f')[1]/K1(P))
            print(f'  inyecto {mi} MJ en los datos reales barajados: recupero {np.mean(v):.1f} ± {np.std(v):.1f}')
        T=np.r_[t.min(),np.median(t),t.max()]; print('error de fase por la efemeride (vueltas):',np.hypot(sT,sP*(T-T0)/P)/P)
