from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
t=pd.read_csv(p/'trajectories.csv');delta=pd.read_csv(p/'systemic_differences.csv')
fig,ax=plt.subplots(1,3,figsize=(12,3.7),layout='constrained');colors={'normal':'#287b87','block':'#ba774c','release':'#785ba2'}
for case in colors:
 v=t[(t.kind=='scar')&(t['mode']=='arrival')&(t.dt==.1)&(t.case==case)];ax[0].plot(v.t,v.W,label=case,color=colors[case]);ax[1].plot(v.t,v.B,label=case,color=colors[case]);ax[0].set_xlim(0,20);ax[1].set_xlim(0,20)
ax[0].set(xlabel='Model time',ylabel='Wound closure fraction',title='A  Epidermal closure');ax[1].set(xlabel='Model time',ylabel='Recruitment index',title='B  Progenitor recruitment');ax[1].axhline(2.2,ls=':',color='.6',label='base threshold (not fitted)') if False else None;ax[0].legend(frameon=False)
for mode,ls in [('baseline','--'),('arrival','-')]:
 v=delta[(delta.kind=='scar')&(delta['mode']==mode)&(delta.dt==.1)];ax[2].plot(v.supply,v.time_difference,'o',ls=ls,label=mode)
ax[2].axhline(0,color='.6',lw=.8);ax[2].set(xlabel='Relative replenishment rate',ylabel='Double − single recovery time',title='C  Retained supply dependence');ax[2].legend(frameon=False)
for x in ax:x.spines[['top','right']].set_visible(False)
fig.savefig(p/'migration_phenotypes.png',dpi=200);fig.savefig(p/'migration_phenotypes.svg');plt.close(fig)
