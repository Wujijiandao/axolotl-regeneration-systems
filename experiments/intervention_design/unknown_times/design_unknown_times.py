'''Local sensitivity experiment. Synthetic prospective score only, not animal data.''' 
from pathlib import Path
import itertools,json
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent; O=P/'results'; F=P/'figures'; O.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
old=P.parent/'baseline'/'results'; rows=pd.read_csv(old/'candidate_contrasts.csv'); prior=pd.read_csv(old/'paired_contrasts.csv'); rows=pd.concat([pd.DataFrame([dict(n=0,local=0,demand=0,spacing=0,rest=0)]),rows],ignore_index=True)
cols=['n','local','demand','spacing','rest']; lookup={tuple(r):i for i,r in enumerate(rows[cols].itertuples(index=False,name=None))}; prior_idx=[lookup[tuple(r)] for r in prior[cols].itertuples(index=False,name=None)]
# timescales unknown, log-param derivatives at nominal finite values; coefficients a=b=c=d=1.
scenarios=list(itertools.product((.5,1.,2.),(1.,4.,16.),(.25,.5,1.,2.)))
def feature(r,td,h,tp):
 n,l,m,spacing,rest=r; t=rest+np.arange(int(n))*spacing
 x=t/td; y=np.log(2)*t/h; z=t/tp
 D=l*np.exp(-x); U=m*np.exp(-y); P=np.exp(-z)
 return [1,D.sum(),U.sum(),n,-P.sum(),(D*x).sum(),(U*y).sum(),-(P*z).sum()]
J=np.array([[feature(r,*s) for r in rows[cols].itertuples(index=False,name=None)] for s in scenarios]); scales=np.sqrt(np.mean(J**2,axis=1)); A=J/scales[:,None,:]
# Fixed scale normalization per scenario across entire candidate library. Include one zero-history reference type.
def metrics(ids):
 sv=np.linalg.svd(A[:,ids,:]/np.sqrt(len(ids)),compute_uv=False); return (sv>1e-10).sum(axis=1),sv[:,-1]
def score(ids):return metrics(ids)[1].min()
# paired exchanges within each n stratum, fixed six pairs, no duplication; start from v4.0
pairs={n:[] for n in (1,2,4)}
for i,r in rows.iterrows():
 if r.n and not r.local:pairs[int(r.n)].append((i,lookup[(r.n,1,r.demand,r.spacing,r.rest)]))
selected=[tuple(prior_idx[i:i+2]) for i in range(0,len(prior_idx),2)]; nstr=[int(rows.iloc[p[0]].n) for p in selected]
def flat(ps):return [0]+[x for p in ps for x in p]
trajectory=[score(flat(selected))]
for sweep in range(10):
 change=False
 for j,n in enumerate(nstr):
  best=score(flat(selected)); bp=selected[j]
  for p in pairs[n]:
   if p in selected:continue
   trial=selected.copy();trial[j]=p; v=score(flat(trial))
   if v>best+1e-12:best=v;bp=p
  if bp!=selected[j]:selected[j]=bp;change=True
 trajectory.append(score(flat(selected)))
 if not change:break
sets={'v4.0 paired (no reference)':prior_idx,'v4.0 paired + reference':[0]+prior_idx,'v4.1 paired + reference':flat(selected),'full candidate set':list(range(len(rows)))}
records=[]
for name,ids in sets.items():
 rank,sv=metrics(ids)
 for (td,h,tp),r,v in zip(scenarios,rank,sv):records.append(dict(design=name,n_types=len(ids),local_tau=td,load_half_life=h,priming_tau=tp,rank=int(r),min_singular=float(v)))
df=pd.DataFrame(records);df.to_csv(O/'unknown_times_rank.csv',index=False)
rows.iloc[flat(selected)].assign(pair=[0]+list(np.repeat(np.arange(1,7),2))).to_csv(O/'paired_redesign.csv',index=False)
pd.DataFrame(dict(sweep=range(len(trajectory)),worst_sv=trajectory)).to_csv(O/'exchange_trace.csv',index=False)
# Explicit boundary: log half-life sensitivity zero at infinite half-life. Compute unnormalized, column norms fixed to finite case reference.
Jinf=np.array([[feature(r,1.,np.inf,tp) for r in rows[cols].itertuples(index=False,name=None)] for tp in (.25,.5,1.,2.)]); assert np.all(Jinf[:,:,6]==0)
assert len(set(flat(selected)))==13 and sorted(nstr)==[1,1,2,2,4,4]
assert np.all(np.diff(trajectory)>=-1e-12)
summary=df.groupby('design').agg(types=('n_types','first'),worst_rank=('rank','min'),worst_sv=('min_singular','min'),median_sv=('min_singular','median')).reset_index();summary.to_csv(O/'summary.csv',index=False);print(summary.to_string(index=False));print(rows.iloc[flat(selected)].to_string(index=False));print(trajectory)
fig,ax=plt.subplots(figsize=(8.2,4.2)); order=list(sets); data=[df.loc[df.design==n,'min_singular'].values for n in order]; ax.boxplot(data,tick_labels=['v4.0 paired','+ reference','v4.1 redesign','Full library'],showfliers=True);ax.set_ylabel('Smallest singular value (scaled Jacobian)');ax.set_title('Unknown timescales: local sensitivity across 36 scenarios');ax.grid(axis='y',alpha=.2);fig.tight_layout();
for ext in ['pdf','svg','png']:fig.savefig(F/f'unknown_times.{ext}',dpi=180)
plt.close(fig)
# Off-grid sensitivity check; no reuse in selection. Same candidate feature scaling.
rng=np.random.default_rng(410); check=np.exp(rng.uniform(np.log([.5,1,.25]),np.log([2,16,2]),size=(128,3)))
Jc=np.array([[feature(r,*s) for r in rows[cols].itertuples(index=False,name=None)] for s in check]); Ac=Jc/np.sqrt(np.mean(Jc**2,axis=1))[:,None,:]
out=[]
for name,ids in sets.items():
 sv=np.linalg.svd(Ac[:,ids,:]/np.sqrt(len(ids)),compute_uv=False)
 for (td,h,tp),v in zip(check,sv[:,-1]):out.append(dict(design=name,local_tau=td,load_half_life=h,priming_tau=tp,min_singular=v))
pd.DataFrame(out).to_csv(O/'offgrid.csv',index=False)
print('Off-grid minima:');print(pd.DataFrame(out).groupby('design').min_singular.min())
