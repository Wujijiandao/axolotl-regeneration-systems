from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
p=pd.read_csv(P/'protocols.csv');t=pd.read_csv(P/'trajectories.csv');p=p[(p.kind=='scar')&(p.dt==.1)];t=t[(t.kind=='scar')&(t.dt==.1)&(t.availability==.25)]
fig,axs=plt.subplots(1,3,figsize=(10.4,3.1),layout='constrained')
colors=['#35637e','#ae7544','#438779'];labels=['Identity only','CT-dependent','SHH + FGF rescue']
for (mode,rescue),color,label in zip([('identity_only',False),('density',False),('density',True)],colors,labels):
 q=t[(t.carrier==mode)&(t.rescue==rescue)];axs[0].plot(q.t,q.restored,color=color,label=label,lw=2);axs[1].plot(q.t,q.SHH,color=color,lw=2);axs[1].plot(q.t,q.FGF8,color=color,ls='--',lw=1.5)
axs[0].set(xlabel='Time after second injury',ylabel='Restored tissue fraction',ylim=(-.03,1.06));axs[0].legend(frameon=False,fontsize=8,loc='upper right');axs[1].set(xlabel='Time after second injury',ylabel='Endogenous signal activity',ylim=(-.03,1.06));axs[1].text(.97,.97,'SHH —\nFGF8 - -',transform=axs[1].transAxes,ha='right',va='top',fontsize=8)
for k,((mode,rescue),color,label) in enumerate(zip([('identity_only',False),('density',False),('density',True)],colors,labels)):
 q=p[(p.carrier==mode)&(p.rescue==rescue)].sort_values('density');axs[2].plot(q.density,q.restored,'o-',color=color,lw=1.7,label=label)
axs[2].set(xlabel='Relative CT source density',ylabel='Final restored fraction',ylim=(-.03,1.06),xticks=[0,.4,1]);
for i,ax in enumerate(axs):ax.spines[['right','top']].set_visible(False);ax.text(-.18,1.03,'ABC'[i],transform=ax.transAxes,weight='bold',fontsize=12)
fig.savefig(P/'carrier_response.pdf');fig.savefig(P/'carrier_response.png',dpi=180)
