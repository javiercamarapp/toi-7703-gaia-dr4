"""Reajuste del radio (solo 2 min, sectores 97 y 105-108; y todos) con batman, comparando supuestos. Tambien la prueba de luz ajena, mas fina."""
import numpy as np,batman,sys
from scipy.optimize import least_squares
z=np.load('datos/transitos.npz'); x,y,e,n,c,k=[z[q] for q in('x','y','e','n','c','keep')]; P=2.1523213
def grupos(sel):
    G=[]
    for cc in np.unique(c[sel]):
        s=sel&(c==cc); w=(2 if cc<5 else 5)/1440; xx=x[s]-z['pA'][0]-z['pA'][1]*n[s]/100
        if cc<5: b=np.round(xx/w); u,i=np.unique(b,return_inverse=True); W=np.bincount(i,1/e[s]**2); G.append((np.bincount(i,xx/e[s]**2)/W,np.bincount(i,y[s]/e[s]**2)/W,W**-.5,cc))
        else: G.append((xx,y[s],e[s],cc))
    return G
def curva(xx,cc,rp,a,b,u1,u2,t0,luz=1.):
    q=batman.TransitParams(); q.t0=t0;q.per=P;q.rp=rp;q.a=a;q.inc=np.degrees(np.arccos(min(1,b/a)));q.ecc=0;q.w=90;q.u=[u1,u2];q.limb_dark='quadratic'
    return 1-luz*(1-batman.TransitModel(q,xx,supersample_factor=3 if cc<5 else 9,exp_time=cc/1440).light_curve(q))
def fit(G,pu,rp=None):
    def r(p):
        k0=p[0] if rp is None else rp; l=1. if rp is None else p[0]
        return np.r_[np.concatenate([(yy-p[6]*curva(xx,cc,k0,p[1],p[2],p[3],p[4],p[5],l))/ee for xx,yy,ee,cc in G]),(p[3]-pu[0])/pu[1],(p[4]-pu[2])/pu[3]]
    B=None
    for a,b in((8.7,.05),(8.2,.35)):
        o=least_squares(r,[.144 if rp is None else min(.99,(.144/rp)**2),a,b,pu[0],pu[2],0,1],bounds=([.01,3,0,0,-.3,-.01,.99],[1.0001,25,1,1,.8,.01,1.01]),x_scale=[.01,1,.2,.1,.1,1e-3,1e-3],diff_step=1e-4)
        if B is None or o.cost<B.cost: B=o
    return B
for nm,sel in(('2 min',k&(c<5)),('todos',k)):
    G=grupos(sel); nd=sum(len(g[0]) for g in G)
    for t,pu in(('u libre (0.45±0.1, 0.15±0.1)',(.45,.1,.15,.1)),('como el borrador (0.40±0.08, u2=0.18)',(.40,.08,.18,1e-4))):
        o=fit(G,pu); C=np.linalg.pinv(o.jac.T@o.jac); s=np.sqrt(np.diag(C)*max(1,2*o.cost/nd)); rho=3*np.pi*o.x[1]**3/(6.674e-8*(P*86400)**2)
        print(f'{nm:6s} {t:40s} Rp/R={o.x[0]:.4f}±{s[0]:.4f} a/R={o.x[1]:.2f} b={o.x[2]:.2f} u=({o.x[3]:.2f},{o.x[4]:.2f}) dens={rho:.2f} chi2/n={2*o.cost/nd:.3f} -> {o.x[0]*.78*9.731:.3f}±{np.hypot(s[0]*.78,o.x[0]*.054)*9.731:.3f} RJ',flush=True)
    if nm=='2 min': c0=fit(G,(.45,.1,.15,.1)).cost
    if nm=='2 min':
        for rp in(.144,.148,.152,.156,.16,.165,.17,.18,.2,.25): o=fit(G,(.45,.1,.15,.1),rp); print(f'   k real {rp}: delta chi2 {2*(o.cost-c0):6.1f}  luz de la estrella tapada {o.x[0]:.3f}',flush=True)
