"""Prueba dura del ajuste 10: ruido no gaussiano, errores mal estimados, atipicas, excentricidad y masa estelar incierta."""
import importlib.util,numpy as np,sys
s=importlib.util.spec_from_file_location('m','codigo/10_fase_7703.py'); m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
rng=np.random.default_rng(int(sys.argv[1])); N=int(sys.argv[2]); P=m.P
print('caso | masa | recuperada (mediana, dispersion) | detecta (p<0.0027) | K<0 a 3s | lim95 mediana, cubre | lim3s mediana, cubre | lim3s<13')
for caso in('normal','colas+atipicas','ruido 2.6','ruido +25%'):
    for mj in(0,5,8,13,20):
        O=[]
        for _ in range(N):
            t=m.visitas(rng); e=3.335*rng.uniform(.75,1.3,88); Ms=.76+.09*rng.normal(); ec=rng.uniform(0,.05); w=rng.uniform(0,2*np.pi)
            ph=2*np.pi*(t-m.T0-rng.normal(0,m.sT))/P; K=m.K1(P,max(Ms,.45))*mj
            v=-K*np.sin(ph)+K*ec*np.cos(2*ph+w)
            z=rng.normal(size=88)
            if caso=='colas+atipicas': z=rng.standard_t(4,88)/2**.5; z[rng.integers(0,88)]=-200.
            f={'normal':.97,'colas+atipicas':.97,'ruido 2.6':.78,'ruido +25%':1.25}[caso]
            r=20+v+z*e*f; md=np.median(r); mad=1.4826*np.median(abs(r-md)); k=abs(r-md)<=5*np.hypot(e,mad)
            a=m.analiza(t[k],r[k],e[k],P,False,0); q=a['f']['K']/a['f']['sK']; hi=((m.M+m.eM)/m.M)**(2/3)
            O.append((a['f']['K']/m.K1(P),q>2.78,q<-3,a['MJ95'],a['MJ3s']*hi))
        O=np.array(O,float); print(f"{caso:15s} {mj:3d} | {np.median(O[:,0]):5.1f} {O[:,0].std():4.1f} | {O[:,1].mean():.2f} | {O[:,2].mean():.3f} | {np.median(O[:,3]):5.1f} {(O[:,3]>=mj).mean():.2f} | {np.median(O[:,4]):5.1f} {(O[:,4]>=mj).mean():.2f} | {(O[:,4]<13).mean():.2f}",flush=True)
