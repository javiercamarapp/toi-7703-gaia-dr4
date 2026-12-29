"""Que objetos caben: ajusta con batman (2 min, SAP corregido) a k real con luz ajena; radio real del que tapa; y compara con dobles escondidas."""
import importlib.util,numpy as np
s=importlib.util.spec_from_file_location('q','codigo/12_segundo_metodo.py'); q=importlib.util.module_from_spec(s); s.loader.exec_module(q)
import batman; from scipy.optimize import least_squares
G=[r for r in q.eventos() if r['cad']<5]; x=np.concatenate([r['x'] for r in G]); y=np.concatenate([r['y'] for r in G]); e=np.concatenate([0*r['x']+r['sg'] for r in G]); u,i=np.unique(np.round(x/(2/1440)),return_inverse=True); W=np.bincount(i,1/e**2); X=np.bincount(i,x/e**2)/W; Y=np.bincount(i,y/e**2)/W; S=W**-.5
def c(k,a,b,u1,u2,t0,per):
    p=batman.TransitParams(); p.t0=t0;p.per=per;p.rp=k;p.a=a;p.inc=np.degrees(np.arccos(min(1,b/a)));p.ecc=0;p.w=90;p.u=[u1,u2];p.limb_dark='quadratic'; return batman.TransitModel(p,X,supersample_factor=3,exp_time=2/1440).light_curve(p)
def fit(k,per=q.P,ld=(.45,.15),w=.1):
    B=None
    for a,b in((8.7,.05),(8.,.4),(7,.7)):
        f=lambda p:np.r_[(Y-p[5]*(1-p[0]*(1-c(k,p[1],p[2],p[3],p[4],p[6],per))))/S,(p[3]-ld[0])/w,(p[4]-ld[1])/w]
        o=least_squares(f,[min(.99,(.144/k)**2),a,b,*ld,1,0],bounds=([.001,2,0,0,-.3,.99,-.01],[1.0001,60,1+k,1,.8,1.01,.01]),x_scale=[.05,1,.2,.1,.1,1e-3,1e-3],diff_step=1e-4)
        if B is None or o.cost<B.cost: B=o
    return B
ks=np.array([.140,.143,.145,.148,.152,.156,.16,.165,.17,.18,.2,.25,.3]); F=[fit(k) for k in ks]; m=min(o.cost for o in F); h=2*m/len(X); print('chi2/n',round(h,2))
for k,o in zip(ks,F): print(f'k {k:.3f} delta chi2 {2*(o.cost-m)/max(1,h):7.1f} luz {o.x[0]:.3f}  b {o.x[2]:.2f}  radio del que tapa {k*.78*9.731:.2f} RJ')
print('si la estrella tapada es mas fria (oscurecimiento 0.35/0.30, estrella enana M):'); 
F2=[fit(k,ld=(.3,.3),w=.15) for k in ks[2:9]]; m2=min(m,*(o.cost for o in F2)); print([(float(k),round(2*(o.cost-m2)/max(1,h),1),round(o.x[0],2)) for k,o in zip(ks[2:9],F2)])
