"""Velocidades por visita de Gaia DR4: hay movimiento al ritmo del transito?
Uso real:   python3 02_velocidades.py --csv epocas.csv --P 2.1523 --T0 <BJD-2457000> --M 0.76
Prueba:     python3 02_velocidades.py --simula
CSV: columnas t (dias, misma escala que T0), rv, err (km/s) ya filtradas a rv_invalid_reason==0.
OJO: antes de usarlo hay que confirmar la escala de tiempo de obs_time_rv en la ficha del archivo.
Modelo: v = g - K sin(2pi(t-T0)/P), orbita circular, fase FIJA por el transito. sigma^2 = err^2 + s^2."""
import argparse, numpy as np
from scipy.optimize import minimize_scalar, brentq
G=6.674e-11; MS=1.989e30; MJ=1.898e27
def K_de_masa(m,P,M): # m en MJ, km/s, de canto
    m=m*MJ; return (2*np.pi*G/(P*86400))**(1/3)*m/(M*MS+m)**(2/3)/1e3
def masa_de_K(K,P,M): 
    return brentq(lambda m:K_de_masa(m,P,M)-K,0,5e3) if K>0 else 0.
def lnL(par,x,rv,err,s):
    pass
def ajusta(x,rv,err,K=None):
    """perfil sobre s y gamma; K libre (con signo) o fija. devuelve lnL,K,sigK,s"""
    def f(ls,full=False):
        s=np.exp(ls); w=1/(err**2+s**2)
        if K is None:
            A=np.c_[np.ones_like(x),x]; C=np.linalg.inv(A.T@(A*w[:,None])); p=C@(A.T@(w*rv)); r=rv-A@p; k=p[1]; sk=C[1,1]**.5
        else:
            y=rv-K*x; g=(w*y).sum()/w.sum(); r=y-g;k=K;sk=0
        L=-.5*(w*r**2).sum()+.5*np.log(w).sum()
        return (L,k,sk,s) if full else -L
    o=minimize_scalar(f,bounds=(np.log(1e-3),np.log(200)),method='bounded'); return f(o.x,True)
def analiza(t,rv,err,P,T0,M,nperm=2000,rng=None):
    rng=rng or np.random.default_rng(1); x=-np.sin(2*np.pi*(t-T0)/P)
    L,K,sK,s=ajusta(x,rv,err); L0=ajusta(x,rv,err,0.)[0]; d=2*(L-L0)
    # azar: se barajan las velocidades entre visitas
    n=sum(2*(ajusta(x,*(lambda i:(rv[i],err[i]))(rng.permutation(len(t))))[0]-ajusta(x,rv,err,0.)[0])>=d for _ in range(nperm))
    # limite superior de una cola a 3 sigma por perfil: 2(L-L(K))=9 con K>Kmejor
    g=lambda k:2*(L-ajusta(x,rv,err,k)[0])-9
    hi=max(K,0)+sK
    while g(hi)<0: hi+=sK
    Kup=brentq(g,max(K,0),hi) if g(max(K,0))<0 else max(K,0)
    return dict(K=K,sK=sK,ruido_extra=s,delta=d,p_azar=(n+1)/(nperm+1),m_mejor=masa_de_K(max(K,0),P,M),K_3s=Kup,m_3s=masa_de_K(Kup,P,M))
def simula(m,P,M,n,sig,rng,mezcla=None):
    t=np.sort(rng.uniform(-1600,430,n)); err=sig*rng.uniform(.7,1.4,n)   # Gaia jul-2014 a ene-2020, en BJD-2457000
    rv=20-K_de_masa(m,P,M)*np.sin(2*np.pi*t/P)+rng.normal(0,err); return t,rv,err*0.8 # errores publicados cortos a proposito
if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('--csv');a.add_argument('--P',type=float);a.add_argument('--T0',type=float);a.add_argument('--M',type=float);a.add_argument('--simula',action='store_true');a=a.parse_args()
    if a.simula:
        rng=np.random.default_rng(7)
        print('masa_real  P   K_real | mediana m_mejor | detecta(p<0.003) | limite 3s cubre la masa real | mediana limite')
        for P in (2.1523,4.3047):
            for m in (0,1,5,10,15,20,30,105):
                R=[analiza(*simula(m,P,.76,52,2.6,rng),P,0.,.76,nperm=0) for _ in range(150)]
                from scipy.stats import norm
                det=np.mean([r['K']/r['sK']>norm.isf(.003) and r['delta']>7.5 for r in R])
                print(f"{m:6.0f} {P:.2f} {K_de_masa(m,P,.76) if m else 0:6.2f} | {np.median([r['m_mejor'] for r in R]):6.1f} | {det:.2f} | {np.mean([r['m_3s']>=m for r in R]):.2f} | {np.median([r['m_3s'] for r in R]):.1f}")
        # calibracion del p por azar
        ps=[analiza(*simula(0,2.1523,.76,52,2.6,rng),2.1523,0.,.76,nperm=150)['p_azar'] for _ in range(80)]
        print('sin planeta: fraccion con p<0.05 =',np.mean(np.array(ps)<.05),' (debe rondar 0.05)')
    else:
        t,rv,e=np.genfromtxt(a.csv,delimiter=',',names=True,unpack=True) if False else np.loadtxt(a.csv,delimiter=',',skiprows=1,unpack=True)[:3]
        print('visitas',len(t))
        for n,P in (('P',a.P),('2P',2*a.P)): print(n,P,analiza(t,rv,e,P,a.T0,a.M))
        # control: 300 periodos vecinos no relacionados
        rng=np.random.default_rng(3); c=[]
        for P in rng.uniform(.7*a.P,1.4*a.P,300): c.append(analiza(t,rv,e,P,rng.uniform(0,P),a.M,nperm=0)['delta'])
        print('control, percentil 99.7 de delta con periodos al azar:',np.percentile(c,99.7))
