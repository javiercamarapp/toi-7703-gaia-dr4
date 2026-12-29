"""TOI-7703: que objetos caben con la curva de TESS.
A) planeta (disco oscuro chico) a P;  B) dos estrellas parecidas a 2P;  C) estrella eclipsante diluida (k libre + luz ajena);
D) curva de fase: abrillantamiento Doppler, elipsoidal y reflexion, con periodos de control para la incertidumbre."""
import glob,numpy as np,sys
from astropy.io import fits
from scipy.optimize import least_squares
P0,T00=2.152321,3934.3194
D='datos/tess/'
A=sorted(glob.glob(D+'*tess-spoc*.fits'))+sorted(glob.glob(D+'tess*_lc.fits'))
def lee(p):
    with fits.open(p) as h:
        d=h[1].data; t=np.array(d['TIME'],float); f=np.array(d['PDCSAP_FLUX'],float); q=d['QUALITY']; s=h[0].header['SECTOR']
        m=np.isfinite(t)&np.isfinite(f)&(q==0); c=round(np.nanmedian(np.diff(t))*1440); f=f[m]; return s,t[m],f/np.median(f),c
# --- eclipse numerico de disco con oscurecimiento cuadratico
R=np.linspace(0,1,401); RM=.5*(R[1:]+R[:-1]); DR=R[1]-R[0]
def eclipse(z,k,u1,u2):
    z=np.atleast_1d(abs(z))[:,None]; r=RM[None]; mu=np.sqrt(1-RM**2); I=1-u1*(1-mu)-u2*(1-mu)**2
    c=(r*r+z*z-k*k)/(2*r*np.maximum(z,1e-9)); fr=np.arccos(np.clip(c,-1,1))/np.pi
    return (fr*I*RM).sum(1)/(I*RM).sum()
def sep(x,P,ar,b):
    ph=2*np.pi*x/P; ci=b/ar; return ar*np.sqrt(np.sin(ph)**2+(ci*np.cos(ph))**2)
def main():
    X=[];Y=[];E=[];N=[];C=[]; S=[lee(p) for p in A]
    for s,t,f,c in S:
        n=np.round((t-T00)/P0).astype(int)
        for k in np.unique(n):
            m=(n==k); x=t[m]-T00-k*P0; y=f[m]; g=abs(x)<.25; x,y=x[g],y[g]; o=abs(x)>.055
            if (abs(x)<.045).sum()<.09*1440/c*.9 or (x[o]<0).sum()<4 or (x[o]>0).sum()<4: continue
            q=np.polyfit(x[o],y[o],1); r=y/np.polyval(q,x); sg=1.4826*np.median(abs(r[o]-np.median(r[o]))); sg=max(sg,1e-4)
            X.append(x);Y.append(r);E.append(0*x+sg);N.append(0*x+k);C.append(0*x+c)
    x,y,e,n,c=map(np.concatenate,(X,Y,E,N,C)); print('transitos completos',len(X),'puntos',len(x),'pares',len({a for a in n if a%2==0}),'impares',len({a for a in n if a%2}))
    # cada cadencia se integra con 7 subpuntos si es larga
    def mod(xx,P,ar,b,k,u1,u2):
        g=np.linspace(-.3,.3,2401); z=sep(g,P,ar,b); L=eclipse(z,k,u1,u2); out=np.empty(len(xx))
        for cc in np.unique(c):
            m=c==cc; ns=1 if cc<5 else 9; off=((np.arange(ns)+.5)/ns-.5)*cc/1440; out[m]=np.mean([np.interp(xx[m]+q,g,L) for q in off],0)
        return out
    # limpieza de atipicos con modelo provisional
    keep=np.ones(len(x),bool)
    def ajusta(fun,starts,lo,hi):
        best=None
        for s0 in starts:
            r=least_squares(lambda p:np.r_[(y[keep]-fun(p)[keep])/e[keep],pri(p)],s0,bounds=(lo,hi),x_scale=np.maximum(np.abs(s0),.01),diff_step=1e-3)
            if best is None or r.cost<best.cost: best=r
        return best
    pri=lambda p:[(p[-2]-.45)/.1,(p[-1]-.15)/.1]     # oscurecimiento TESS para ~4700 K, amplio
    ep=n*1.
    fa=lambda p:1-mod(x-p[0]-p[1]*ep/100,P0,p[2],p[3],p[4],p[5],p[6])
    lo=[-.01,-.01,3,0,.05,0,-.2]; hi=[.01,.01,30,1.1,.3,1,.6]
    r=ajusta(fa,[[0,0,8.6,.1,.143,.45,.15]],lo,hi); res=(y-fa(r.x))/e; keep=abs(res)<4.5
    r=ajusta(fa,[[0,0,8.6,.1,.143,.45,.15],[0,0,8.,.4,.145,.45,.15]],lo,hi); J=np.linalg.inv(r.jac.T@r.jac); nk=keep.sum(); chiA=2*r.cost
    fac=(chiA/nk)
    print('A planeta: chi2',round(chiA,1),'puntos',nk,dict(zip(['t0','dP/100ep','a/R','b','Rp/R','u1','u2'],[f'{a:.5f}±{b:.5f}' for a,b in zip(r.x,np.sqrt(np.diag(J)*fac))])))
    ar=r.x[2]; print('  densidad estelar (g/cm3) si orbita a P: %.2f ; si 2P: %.2f'%tuple(3*np.pi*ar**3/(6.674e-8*(q*P0*86400)**2)*w for q,w in((1,1),(2,8))))
    # B: gemelas a 2P. pares: 2 tapa a 1; impares: 1 tapa a 2. fr=luz de 2/total
    def fb(p):
        t0,dp,ar1,b1,k,fr,u1,u2=p; xx=x-t0-dp*ep/100
        L1=(1-fr)*mod(xx,2*P0,ar1,b1,k,u1,u2); L2=fr*mod(xx,2*P0,ar1/k,b1/k,1/k,u1,u2); return 1-np.where(n%2==0,L1,L2)
    lo=[-.01,-.01,2,0,.5,.0,0,-.2]; hi=[.01,.01,60,2.6,1.5,1,1,.6]
    st=[[0,0,a,b,k,.5,.45,.15] for a in(12,20,30) for b,k in((1.75,1.),(1.6,.85),(1.9,1.15),(1.4,.6))]
    rb=ajusta(fb,st,lo,hi); print('B dos estrellas a 2P: chi2',round(2*rb.cost,1),'peor que A por',round((2*rb.cost-chiA)/fac,1),'(ya escalado)',np.round(rb.x,4))
    # C: k libre con dilucion
    print('C con luz ajena: k real, chi2 extra escalado, fraccion de luz que tendria la estrella eclipsada')
    for k in (.143,.15,.155,.16,.17,.18,.2,.25,.3,.4,.6,1.):
        fc=lambda p:1-p[4]*mod(x-p[0]-p[1]*ep/100,P0,p[2],p[3],k,p[5],p[6])
        rc=ajusta(fc,[[0,0,8.6,.1,min(1,(.143/k)**2),.45,.15],[0,0,8,.6,min(1,(.143/k)**2),.45,.15],[0,0,9,.95,.5,.45,.15]],[-.01,-.01,1.5,0,0,0,-.2],[.01,.01,40,1.+k,1.0001,1,.6]); print(f'  {k:.3f} {(2*rc.cost-chiA)/fac:9.1f}  luz={rc.x[4]:.3f} b={rc.x[3]:.2f} a/R={rc.x[2]:.2f}')
    np.savez(D+'../transitos.npz',x=x,y=y,e=e,n=n,c=c,keep=keep,mA=fa(r.x),mB=fb(rb.x),pA=r.x,pB=rb.x)
if __name__=='__main__': main()
