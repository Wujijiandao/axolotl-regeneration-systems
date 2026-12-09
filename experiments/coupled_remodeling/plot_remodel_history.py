from pathlib import Path
import shutil
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
A=Path(__file__).resolve().parent
x=pd.read_csv(A/'transport_results.csv');r=pd.read_csv(A/'refinement_results.csv');t=pd.concat([x,r],ignore_index=True)
a=x.query('dt == 0.2 and n == 12 and supply == 0.25 and repair_rate_second == 0.035 and carrier_feedback').set_index('transport').loc[['off','diffusion','attraction']]
b=t.query('supply == 1 and transport == "off" and repair_rate_second == 0.004').sort_values(['dt','carrier_feedback'])
fig,axs=plt.subplots(1,2,figsize=(10,3.9),layout='constrained'); plt.rcParams.update({'font.size':10})
ax=axs[0]; xx=np.arange(3); ax.bar(xx,a.initial2_cv,color='#46788b',width=.6,label='Cartilage CV');ax.set_xticks(xx,['No added\ntransport','Diffusion','Attraction']);ax.set_ylabel('Cartilage coefficient of variation');ax.set_ylim(0,1.85);ax.set_title('A  Prior tissue organization',loc='left',fontweight='bold'); ax2=ax.twinx();ax2.plot(xx,a.loss2,'o-',color='#ae6b38',label='Subsequent resorption');ax2.set_ylim(.06,.08);ax2.set_ylabel('Resorption (model mass)',color='#ae6b38');ax2.tick_params(axis='y',colors='#ae6b38');ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
ax=axs[1];ds=[.2,.1,.05]; pos=np.arange(3)
for j,c in enumerate([True,False]):
 vals=[100*b[(b.dt==d)&(b.carrier_feedback==c)].day20_distal.iloc[0] for d in ds]; ax.bar(pos+(j-.5)*.34,vals,width=.33,label='Density feedback' if c else 'Identity only',color=['#46788b','#be946a'][j])
ax.set_xticks(pos,['0.20 / 12','0.10 / 24','0.05 / 24']);ax.set_xlabel('Time step / transverse cells');ax.set_ylabel('Distal target mass at time 20 (%)');ax.set_ylim(0,65);ax.set_title('B  Stump repair and subsequent growth',loc='left',fontweight='bold');ax.legend(loc='upper right',frameon=False,fontsize=8);ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
fig.savefig(A/'remodel_history.pdf',bbox_inches='tight');plt.close(fig)
