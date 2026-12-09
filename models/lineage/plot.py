from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
x=pd.read_csv(p/'trajectories.csv');x=x[(x.kind=='scar')&(x.migration=='arrival')&(x.dt==.1)]
fig,ax=plt.subplots(1,3,figsize=(11.5,3.55),layout='constrained')
cols=['cartilage','soft_ct','muscle','schwann','epidermis','precursor'];labels=['Cartilage','Soft CT','Muscle','Schwann','Epidermal','CT precursor']
colors=['#536b93','#5e9b9b','#b86d50','#a68a50','#a8a5b5','#d4e6df']
for a,case,title in [(ax[0],'normal','A  Ordinary growth'),(ax[1],'muscle_loss','B  Myogenic supply absent')]:
 d=x[(x.case==case)&(x['mode']=='compensated')];a.stackplot(d.t,*[d[c] for c in cols],labels=labels,colors=colors);a.set(xlabel='Model time',ylabel='Fraction of tissue deficit',title=title,xlim=(0,100),ylim=(0,1.05));a.spines[['top','right']].set_visible(False)
ax[0].legend(loc='lower right',fontsize=7,frameon=True,ncol=2)
for mode,label,ls in [('limited','Source-limited','-'),('compensated','Compensated','--'),('pooled','Unrestricted',':')]:
 d=x[(x.case=='muscle_loss')&(x['mode']==mode)];ax[2].plot(d.t,d.restored,ls=ls,c='#3c4b64',label=label);ax[2].plot(d.t,d.typed_coverage,ls=ls,c='#a75e45')
ax[2].set(xlabel='Model time',ylabel='Recovery fraction',title='C  Amount and composition',xlim=(0,100),ylim=(0,1.05));ax[2].spines[['top','right']].set_visible(False);ax[2].legend(fontsize=7,loc='lower right',frameon=False);ax[2].text(47,.87,'Total tissue',color='#3c4b64',fontsize=8);ax[2].text(65,.58,'Typed coverage',color='#a75e45',fontsize=8)
fig.savefig(p/'lineage_composition.pdf');fig.savefig(p/'lineage_composition.png',dpi=180)
