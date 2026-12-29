"""Comprobaciones de la REGLA (2, 4, 5) y extras pedidos: visitas marcadas, tendencia, periodos libres, excentricidad, luz ajena. No cambia el ajuste principal."""
import importlib.util,csv,numpy as np
s=importlib.util.spec_from_file_location('m','codigo/10_fase_7703.py'); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); P,T0=m.P,m.T0; rng=np.random.default_rng(3)
R=list(csv.DictReader(open('datos/gaia/gaia_velocidades_TOI-7703.csv'))); g=lambda k:np.array([float(r[k] or 'nan') for r in R])
jd=g('obs_time_rv')+2455197.5; T=jd-1.550519768e-8*(jd-2443144.5003725)-2457000; V,E=g('radial_velocity'),g('radial_velocity_error'); ok=g('rv_invalid_reason')==0; gr=g('grvs_invalid_reason')==0; oc=g('rv_outlier_condition'); st=g('outlier_status'); op=g('rv_outlier_probability')
i=np.argmin(V); print('la de',V[i],': razon',R[i]['rv_invalid_reason'],'cond',oc[i],'estado',st[i],'prob',op[i]); print('estado!=0:',[(round(V[j],1),round(E[j],1),st[j],op[j],oc[j]) for j in np.flatnonzero((st!=0)|(op>.05))])
def x(t,p=P): return -np.sin(2*np.pi*(t-T0)/p)
def corre(k,nm):
    a=m.analiza(T[k],V[k],E[k],P,False,0); b=m.analiza(T[k],V[k],E[k],2*P,True,0); q=a['s']; print(f"{nm:44s} n={k.sum():2d} K={q['K']:+.3f}±{q['sK']:.3f} km/s  masa {q['K']/m.K1(P):+.1f}±{q['sK']/m.K1(P):.1f} MJ  <{a['MJ95']:.1f} (95%) <{a['MJ3s']:.1f} (3s) | 4.30 d <{b['MJ95']:.1f} <{b['MJ3s']:.1f}"); return q['K'],q['sK']
corre(ok,'principal'); corre(ok&gr,'sin las marcadas en grvs'); corre(ok&(oc==0),'sin rv_outlier_condition'); corre(ok&(st==0),'sin outlier_status'); corre(ok&gr&(oc==0)&(st==0)&(op<.05),'sin ninguna marca'); corre(ok&(E<np.quantile(E[ok],.8)),'sin el 20 % de mas error')
al=np.ones(len(V),bool); w=1/E**2; X=np.c_[np.ones(89),x(T)]; C=np.linalg.inv(X.T@(X*w[:,None])); p=C@(X.T@(w*V)); print('con la de -657 a la fuerza: K=%.1f±%.2f (absurdo: una sola visita manda)'%(p[1],C[1,1]**.5))
t,v,e=T[ok],V[ok],E[ok]; md=np.median(t); a=corre(ok&(T<=md),'mitad temprana'); b=corre(ok&(T>md),'mitad tardia'); print('REGLA 4: difieren %.1f sigma'%(abs(a[0]-b[0])/np.hypot(a[1],b[1])))
ps=np.r_[np.linspace(1.6,2.12,150),np.linspace(2.19,2.9,150)]; z=[(lambda q:q[1]/q[2])(m.ll(x(t,p),v,e,None,'f')) for p in ps]; print('REGLA 2: dispersion %.2f media %+.2f'%(np.std(z),np.mean(z)))
J=[m.ll(x(np.delete(t,j)),np.delete(v,j),np.delete(e,j),None,'s')[1]/m.K1(P) for j in range(len(t))]; print('quitando una visita a la vez la masa va de %.1f a %.1f MJ'%(min(J),max(J)))
print('media sin2 de la fase %.2f; chi2 constante %.1f con 87 g.l.'%(np.mean(x(t)**2),(((v-(v/e**2).sum()/(1/e**2).sum())/e)**2).sum()))
def wls(A,y=v): w=1/e**2; C=np.linalg.inv(A.T@(A*w[:,None])); p=C@(A.T@(w*y)); return p,np.sqrt(np.diag(C)),(((y-A@p)/e)**2).sum()
u=(t-t.mean())/365.25; o=np.ones_like(t); p,s_,c0=wls(np.c_[o,u]); print('tendencia %.2f±%.2f km/s por ano (%.1f sigma)'%(p[1],s_[1],abs(p[1]/s_[1]))); p,s_,c=wls(np.c_[o,u,u*u]); print('curvatura %.2f±%.2f'%(p[2],s_[2])); p,s_,c=wls(np.c_[o,u,x(t)]); print('K con tendencia %.3f±%.3f -> masa %.1f±%.1f'%(p[2],s_[2],p[2]/m.K1(P),s_[2]/m.K1(P)))
ph=2*np.pi*(t-T0)/P; p,s_,c=wls(np.c_[o,-np.sin(ph),np.cos(ph)]); print('fase libre a P: sen %.2f±%.2f cos %.2f±%.2f'%(p[1],s_[1],p[2],s_[2]))
# periodos libres
f=np.arange(1/1500,1/.6,1/1900/6); w=1/e**2
def per(y):
    y=y-(w*y).sum()/w.sum(); best=[]; 
    for F in np.array_split(f,40):
        a=2*np.pi*np.outer(F,t); c_,s_=np.cos(a),np.sin(a); W=w/w.sum(); C=(c_*W).sum(1);S=(s_*W).sum(1); YC=(c_*W*y).sum(1);YS=(s_*W*y).sum(1); CC=(c_**2*W).sum(1)-C*C;SS=(s_**2*W).sum(1)-S*S;CS=(c_*s_*W).sum(1)-C*S; D=CC*SS-CS**2; best.append((SS*YC**2+CC*YS**2-2*CS*YC*YS)/(D*(W*y*y).sum()))
    return np.concatenate(best)
q=per(v); top=np.argsort(q)[::-1]; k=[]
for j in top:
    if all(abs(f[j]-f[h])>1/1900*2 for h in k): k.append(j)
    if len(k)==4: break
import time; t0=time.time(); null=[]
E0=e.copy(); 
while len(null)<300 and time.time()-t0<45: null.append(per(v[rng.permutation(len(v))]).max())
null=np.array(null); print('periodos libres 0.6 a 1500 d, los mayores:',[(round(1/f[j],4),round(q[j],3),'azar %.2f'%np.mean(null>=q[j])) for j in k],'barajados',len(null)); jj=abs(f-1/P).argmin(); print('potencia a P: %.3f'%q[jj])
# excentricidad y luz ajena
for emax in(.05,.1,.3):
    B=0
    for ec in np.linspace(0,emax,4):
        for wv in np.linspace(0,2*np.pi,24,endpoint=False):
            f0=np.pi/2-wv; E1=2*np.arctan(np.sqrt((1-ec)/(1+ec))*np.tan(f0/2)); Mt=E1-ec*np.sin(E1); M_=np.mod(Mt+ph,2*np.pi); Ex=M_.copy()
            for _ in range(60): Ex=M_+ec*np.sin(Ex)
            nu=2*np.arctan2(np.sqrt(1+ec)*np.sin(Ex/2),np.sqrt(1-ec)*np.cos(Ex/2)); y=np.cos(nu+wv)+ec*np.cos(wv); L=m.limite(y,v,e,'s',3)*np.sqrt(1-ec**2)/m.K1(P); B=max(B,L)
    print(f'excentricidad hasta {emax}: limite 3 sigma, peor caso {B:.1f} MJ')
hi=((m.M+m.eM)/m.M)**(2/3); q=m.analiza(t,v,e,P,False,0); print('limites con masa estelar +1 sigma: %.1f (95%%) %.1f (3s); y ademas 24 %% de luz ajena quieta: %.1f %.1f'%(q['MJ95']*hi,q['MJ3s']*hi,q['MJ95']*hi/.76,q['MJ3s']*hi/.76))
