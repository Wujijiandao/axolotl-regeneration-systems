from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).parent;h=pd.read_csv(P/'history.csv');s=pd.read_csv(P/'spectra.csv');e=pd.read_csv(P/'endpoints.csv');h=h[(h.kind=='scar')&(h.chi==.12)&(h.n==41)&(h.dt==.02)];s=s[(s.kind=='scar')&(s.chi==.12)&(s.n==41)&(s.dt==.02)]
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,ax=plt.subplots(2,2,figsize=(9.4,6.8),layout='constrained'); colors={'fixed':'#6b7480','early':'#287c87','linear':'#986b37','late':'#9e4164'}
for k,col in colors.items():
 a=h[h.schedule==k];b=s[s.schedule==k];label={'fixed':'Fixed final width','early':'Early expansion','linear':'Intermediate expansion','late':'Late expansion'}[k]
 ax[0,0].plot(a.t,a.width,label=label,c=col);ax[0,1].plot(a.t,a.precursor/a.width,c=col);ax[1,0].plot(a.t,a.instant_rate,c=col);ax[1,1].plot(b['mode'],b.cartilage_gain,c=col,label=label);ax[1,1].scatter(b['mode'],b.numeric_gain,edgecolors=col,s=14,facecolors='none')
ax[0,0].set(xlabel='Model time',ylabel='Width',title='Prescribed tissue expansion');ax[0,0].legend(frameon=False,fontsize=8)
ax[0,1].set(xlabel='Model time',ylabel='Mean precursor density',title='Density history');ax[1,0].axhline(0,c='.4',lw=.7,ls='--');ax[1,0].set(xlabel='Model time',ylabel='Largest modal growth rate',title='Transient opportunity for condensation');ax[1,1].set(xlabel='Transverse cosine mode',ylabel='Relative cartilage amplitude',yscale='log',title='Maturation-weighted modal selection',xticks=[1,4,7,10,13,16]);
for i,a in enumerate(ax.flat):a.text(-.12,1.055,'ABCD'[i],transform=a.transAxes,weight='bold',fontsize=12)
fig.savefig(P/'growth_selection.pdf');fig.savefig(P/'growth_selection.png',dpi=180)
