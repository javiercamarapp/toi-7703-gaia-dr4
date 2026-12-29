"""Probabilidad de falso positivo con TRICERATOPS 1.1.0 (Giacalone et al. 2021), sin consultar MAST, Gaia ni TRILEGAL (cerrados en este equipo).
Se le da a mano: la estrella (cabeceras de TESS), la curva plegada y un fondo de estrellas propio y sencillo (modelo de disco, ver fondo()).
Uso: 18_falsa_alarma.py semilla N factor_fondo [curva_de_contraste filtro]"""
import sys,os,glob,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from triceratops import triceratops as tr
seed,N,ff=int(sys.argv[1]),int(float(sys.argv[2])),float(sys.argv[3]); cc=sys.argv[4] if len(sys.argv)>4 else None; np.random.seed(seed); rng=np.random.default_rng(seed)
def fondo(path):
    """conteo en 0.1 grados cuadrados a b=-58: secuencia principal, disco fino (300 pc) y grueso (900 pc, 12 %), hasta T=21; factor_fondo lo multiplica"""
    M=np.array([.1,.15,.2,.3,.4,.5,.6,.7,.8,.9,1.,1.2]); MT=np.array([12.9,11.6,10.8,9.6,8.7,7.9,7.0,6.1,5.4,4.9,4.4,3.7]); Te=np.array([2800,3000,3200,3400,3550,3750,4050,4450,4950,5400,5770,6300]); R=np.array([.12,.17,.22,.31,.40,.49,.58,.67,.76,.86,1.,1.25])
    r=np.linspace(5,20000,40000); z=r*np.sin(np.radians(58)); rho=.10*(np.exp(-z/300)+.12*np.exp(-z/900)+.004); dN=rho*(.1*(np.pi/180)**2)*r**2*(r[1]-r[0]); n=rng.poisson(dN.sum()*ff*.02) if dN.sum()*ff>5e6 else rng.poisson(dN.sum()*ff); d=rng.choice(r,n,p=dN/dN.sum())
    m=np.exp(np.interp(rng.random(n),*(lambda x:(np.cumsum(x[1])/x[1].sum(),np.log(x[0])))((lambda q:(q,q*np.where(q<.5,(q/.5)**-1.3,(q/.5)**-2.3)))(np.geomspace(.1,1.2,400))))); T=np.interp(m,M,MT)+5*np.log10(d/10); k=T<21; m,T=m[k],T[k]; R_=np.interp(m,M,R); te=np.interp(m,M,Te)
    pd.DataFrame(dict(Mact=m,logg=4.438+np.log10(m/R_**2),logTe=np.log10(te),J=T-.9,H=T-1.5,Ks=T-1.7,TESS=T,**{'[M/H]':-.2})).to_csv(path); return len(m)
# curva plegada, 2 min, PDCSAP
z=np.load('datos/transitos.npz'); k=z['keep']&(z['c']<5); x=z['x'][k]-z['pA'][0]-z['pA'][1]*z['n'][k]/100; y,e=z['y'][k],z['e'][k]; g=abs(x)<.12; b=np.round(x[g]/(4/1440)); u,i=np.unique(b,return_inverse=True); w=np.bincount(i,1/e[g]**2); t=np.bincount(i,x[g]/e[g]**2)/w; f=np.bincount(i,y[g]/e[g]**2)/w; s=float(np.median(w**-.5))*float(os.environ.get('SIGMA_X','1'))  # SIGMA_X agranda el error: la senal es tan nitida que con el error real el muestreo al azar no converge
d=object.__new__(tr.target); d.ID=88507544; d.mission='TESS'; d.sectors=np.array([97,105,106,107,108]); p=f'/tmp/fondo_{seed}_{ff}.csv'; nb=fondo(p); d.trilegal_fname=p; d.trilegal_url=None; d.background_population_source='trilegal'
d.stars=pd.DataFrame(dict(ID=['88507544'],Tmag=[12.145],Jmag=[11.281],Hmag=[10.775],Kmag=[10.636],ra=[47.7706],dec=[-29.7579],mass=[.76],rad=[.780],Teff=[4737.],plx=[5.0465],fluxratio=[1.],tdepth=[.0235])); d.stars['sep (arcsec)']=0.; d.stars['PA (E of N)']=0.
kw=dict(contrast_curve_file=cc,filt=sys.argv[5]) if cc else {}
d.calc_probs(time=t,flux_0=f,flux_err_0=s,P_orb=2.1523213,N=N,parallel=True,verbose=0,exptime=4/1440,nsamples=5,**kw)
q=d.probs; q=q[q['scenario']!='']; P=q.set_index('scenario')['prob']; print('semilla',seed,'puntos',len(t),'sigma ppm',round(s*1e6),'fondo (0.1 gr2)',nb,'| FPP',f'{float(d.FPP):.3g}','NFPP',f'{float(d.NFPP):.3g}'); print({a:float(f'{v:.2g}') for a,v in P.items()}); eb=[a for a in P.index if 'EB' in a]; print('suma de dobles estelares %.3g'%P[eb].sum()); print(q[['scenario','M_s','R_s','P_orb','b','R_p','M_EB','R_EB']].round(2).to_string() if seed==1 else '')
