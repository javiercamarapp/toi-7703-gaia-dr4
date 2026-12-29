import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
z=np.load('datos/transitos.npz'); x,y,k,A,B=[z[q] for q in('x','y','keep','mA','mB')]; k=k&(z['c']<5)
h=x[k]*24; w=5/60; b=np.floor(h/w).astype(int); u,i,n=np.unique(b,return_inverse=True,return_counts=True); g=n>20
m=lambda v:(np.bincount(i,v[k])/n)[g]; t=(np.bincount(i,h)/n)[g]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':'#0b0b0b','axes.labelcolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
f,a=plt.subplots(figsize=(8.6,5.2),dpi=170); f.patch.set_facecolor('#fcfcfb'); a.set_facecolor('#fcfcfb')
a.plot(t,1e2*(m(A)-1),color='#2a78d6',lw=2,label='A dark object the size of Jupiter'); a.plot(t,1e2*(m(B)-1),color='#eb6834',lw=2,label='Best case with two similar stars')
a.scatter(t,1e2*(m(y)-1),s=26,color='#0b0b0b',edgecolor='#fcfcfb',lw=.8,zorder=5,label='What TESS measured (5-minute averages)')
a.set_xlim(-3,3); a.set_ylim(-3.05,.35); a.set_xlabel('Hours from mid-transit'); a.set_ylabel('Change in starlight (%)')
a.grid(axis='y',color='#e6e5e1',lw=.8); a.set_axisbelow(True); [a.spines[s].set_visible(False) for s in('top','right','left')]; a.spines['bottom'].set_color('#c9c8c3'); a.tick_params(length=0)
a.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.14),ncol=1,fontsize=10); f.suptitle('TOI-7703: the dip does not look like two stars',x=.02,ha='left',fontsize=14,fontweight='bold')
f.tight_layout(); import os; os.makedirs('figures',exist_ok=True); f.savefig('figures/transit.png')
