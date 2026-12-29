"""Junta curvas TESS bajadas de MAST (FITS: SPOC *_lc.fits, TESS-SPOC, QLP) y corre las pruebas de transito.
Uso: python3 04_lee_fits.py --P 2.1523 [--T0 xxxx] [--dur 2.0] archivo1.fits archivo2.fits ...
Limpia por QUALITY, aplana por sector con mediana movil que ignora el transito, busca T0 y afina P, y repite a P y a 2P."""
import sys, argparse, importlib.util, os, numpy as np
from astropy.io import fits
def mod(n):
    s=importlib.util.spec_from_file_location(n,os.path.join(os.path.dirname(os.path.abspath(__file__)),n+'.py')); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
tr=mod('03_transitos')
def lee(p,bruto=False):
    with fits.open(p) as h:
        d=h[1].data; n=[c.upper() for c in d.names]; H=h[0].header
        fl=[c for c in (['SAP_FLUX'] if bruto else ['PDCSAP_FLUX','KSPSAP_FLUX','DET_FLUX','SAP_FLUX']) if c in n]
        g=lambda *k:next((np.array(d[c],float) for c in k if c in n),None)
        t=np.array(d['TIME'],float); q=np.array(d['QUALITY'],int) if 'QUALITY' in n else 0*t
        f=np.array(d[fl[0]],float); cx=g('MOM_CENTR1','SAP_X'); cy=g('MOM_CENTR2','SAP_Y')
        info=dict(archivo=os.path.basename(p),sector=H.get('SECTOR'),tic=H.get('TICID'),tmag=H.get('TESSMAG'),flujo=fl[0],crowdsap=h[1].header.get('CROWDSAP'),cadencia_s=round(np.nanmedian(np.diff(t))*86400))
    m=np.isfinite(t)&np.isfinite(f)&(q==0); return t[m],f[m],(cx[m] if cx is not None else np.full(m.sum(),np.nan)),(cy[m] if cy is not None else np.full(m.sum(),np.nan)),info
def bina(t,Y,w=10/1440):
    b=np.floor(t/w).astype(int); u,i=np.unique(b,return_inverse=True); c=np.bincount(i); return np.bincount(i,t)/c,[np.bincount(i,y)/c for y in Y]
def aplana(t,f,oculta,w=0.8,suma=False):
    o=np.empty_like(f)
    for i in range(len(t)):
        m=(abs(t-t[i])<w/2)&~oculta; 
        if m.sum()<8: m=(abs(t-t[i])<w)&~oculta
        o[i]=np.median(f[m]) if m.sum() else np.nan
    return f-o if suma else f/o
def busca(t,f,P,dur,T0=None):
    """ajuste de caja: afina T0 y P"""
    best=(-1e9,None,None); base=t[-1]-t[0]
    for dP in np.linspace(-1,1,81)*min(.002*P,.3*P*dur/24/ max(base/P,1)*8):
        p=P+dP; ph=(t%p); 
        for T in (np.arange(0,p,dur/24/6) if T0 is None else (T0+np.arange(-.2,.2,dur/24/6))%p):
            x=(ph-T+p/2)%p-p/2; i=abs(x)<dur/48
            if i.sum()<5: continue
            s=(1-f[i]).mean()*np.sqrt(i.sum())
            if s>best[0]: best=(s,p,T)
    s,p,T=best; T=T+p*np.round((t[0]-T)/p+.5); return p,T
if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('f',nargs='+'); a.add_argument('--P',type=float,required=True); a.add_argument('--T0',type=float); a.add_argument('--dur',type=float,default=2.); a=a.parse_args()
    S=[lee(p) for p in a.f]; S.sort(key=lambda s:s[0][0])
    T=[];F=[];X=[];Y=[]
    for t,f,cx,cy,i in S:
        print(i,'puntos',len(t)); f=f/np.median(f)
        if i['cadencia_s']<500: t,(f,cx,cy)=bina(t,(f,cx,cy))
        T.append(t);F.append(f);X.append(cx);Y.append(cy)
    F1=[aplana(t,f,abs(f-np.median(f))>.012) for t,f in zip(T,F)]
    t=np.concatenate(T); f1=np.concatenate(F1); k=np.isfinite(f1); P,T0=busca(t[k],f1[k],a.P,a.dur,a.T0)
    oc=[abs(tr.fase(x,T0,P))<.75*a.dur/24 for x in T]
    f=np.concatenate([aplana(x,y,o) for x,y,o in zip(T,F,oc)]); cx=np.concatenate([aplana(x,y,o,suma=True) for x,y,o in zip(T,X,oc)]); cy=np.concatenate([aplana(x,y,o,suma=True) for x,y,o in zip(T,Y,oc)])
    k=np.isfinite(f)&(f<1.02); hay=np.isfinite(cx).mean()>.5; kk=k&np.isfinite(cx)&np.isfinite(cy) if hay else k
    print(f'P={P:.6f} T0={T0:.4f} puntos={kk.sum()}'); print('todo:',tr.analiza(t[kk],f[kk],P,T0,a.dur,*( (cx[kk],cy[kk]) if hay else (None,None))))
    ini=0
    for s,x in zip(S,T):
        m=np.zeros(len(t),bool); m[ini:ini+len(x)]=1; ini+=len(x); m&=kk; 
        try: print('sector',s[4]['sector'],tr.analiza(t[m],f[m],P,T0,a.dur,*((cx[m],cy[m]) if hay else (None,None))))
        except Exception as e: print('sector',s[4]['sector'],'sin medida:',e)
    np.savez(os.path.splitext(os.path.abspath(a.f[0]))[0]+'_juntas.npz',t=t[kk],f=f[kk],cx=cx[kk],cy=cy[kk],P=P,T0=T0)
