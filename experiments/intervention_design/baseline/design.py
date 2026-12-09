"""Stage IV pilot: synthetic contrast geometry, not a fitted biological model.
No animal-level observations or intervention effects are assumed. Time in units of H.
"""
from pathlib import Path
import itertools, json
import numpy as np,pandas as pd
from scipy.stats import binom
P=Path(__file__).resolve().parent; O=P/'results'; O.mkdir(exist_ok=True)
# n: prior injuries across animal; local: all at target vs all remote; demand per injury;
# spacing and rest varied independently (last prior injury age = rest).
scenarios=list(itertools.product((1.,4.,np.inf),(.25,.5,1.,2.)))
rows=[dict(n=n,local=l,demand=d,spacing=s,rest=r) for n,l,d,s,r in itertools.product((1,2,4),(0,1),(.5,1.,1.5),(.5,1.,2.),(.5,1.,2.)) if n>1 or s==1.]
# a naïve comparator (zero history) is implicit in each contrast; no intercept fitted.
def features(row,half,tau):
 t=row['rest']+np.arange(row['n'])*row['spacing']; d=row['demand']; local=row['local']
 return [local*np.exp(-t).sum(),d*np.exp(-np.log(2)*t/half).sum(),row['n'],np.exp(-t/tau).sum()]
X=np.array([[features(r,h,t) for r in rows] for h,t in scenarios]); scales=np.sqrt((X**2).mean(axis=1)); X=X/scales[:,None,:]
def evaluate(idx):
 a=X[:,idx,:]/np.sqrt(len(idx));sv=np.linalg.svd(a,compute_uv=False);rank=(sv>1e-10).sum(axis=1);return rank,sv[:,-1]
sets={'fixed demand / timing':[i for i,r in enumerate(rows) if r['demand']==1 and r['spacing']==1 and r['rest']==1], 'vary rest / spacing':[i for i,r in enumerate(rows) if r['demand']==1], 'vary demand, fixed timing':[i for i,r in enumerate(rows) if r['spacing']==1 and r['rest']==1], 'full factorial':list(range(len(rows)))}
# greedy D-optimal-ish maximin regularized determinant, fixed deterministic tie break.
# Each row is a proposed contrast type, not a single animal. No sample-size claim.
chosen=[]; mats=np.broadcast_to(np.eye(4)*.01,(len(scenarios),4,4)).copy()
for k in range(12):
 scores=np.full(len(rows),-np.inf)
 for i in range(len(rows)):
  if i in chosen:continue
  v=X[:,i,:];a=mats+v[:,:,None]*v[:,None,:];scores[i]=np.linalg.slogdet(a)[1].min()
 i=int(scores.argmax());chosen.append(i);v=X[:,i,:];mats+=v[:,:,None]*v[:,None,:]
sets['greedy 12 contrast types']=chosen
# A paired alternative enforces n coverage and exact local/remote matches.
paired=[]; mats=np.broadcast_to(np.eye(4)*.01,(len(scenarios),4,4)).copy()
lookup={tuple(r.values()):i for i,r in enumerate(rows)}
for n in (1,2,4,1,2,4):
 best=None
 for i,r in enumerate(rows):
  if r['n']!=n or r['local']!=0 or i in paired:continue
  j=lookup[(n,1,r['demand'],r['spacing'],r['rest'])];v=X[:,[i,j],:];a=mats+np.einsum('sri,srj->sij',v,v);score=np.linalg.slogdet(a)[1].min()
  if best is None or score>best[0]:best=(score,i,j,a)
 _,i,j,mats=best;paired.extend([i,j])
sets['paired stratified 12 types']=paired
metrics=[]
for name,idx in sets.items():
 rank,sv=evaluate(idx)
 for (h,t),r,s in zip(scenarios,rank,sv):metrics.append(dict(design=name,n_types=len(idx),half_life=h,priming_tau=t,rank=int(r),min_singular=float(s)))
pd.DataFrame(metrics).to_csv(O/'design_rank.csv',index=False)
pd.DataFrame([dict(order=k+1,**rows[i]) for k,i in enumerate(chosen)]).to_csv(O/'selected_contrasts.csv',index=False)
pd.DataFrame([dict(pair=k//2+1,**rows[i]) for k,i in enumerate(paired)]).to_csv(O/'paired_contrasts.csv',index=False)
pd.DataFrame(rows).to_csv(O/'candidate_contrasts.csv',index=False)
# Follow-up conditional survival among observed non-outgrowth at H. No permanent fraction fitted.
f=16/28;out=[]
for p in np.linspace(0,f,9):
 s=(f-p)/(1-p)
 for m in (1,2,3,5):
  rem=p+(1-p)*s**m;out.append(dict(persistent_fraction=p,horizon=m,no_outgrowth=rem,conditional_remaining=rem/f))
pd.DataFrame(out).to_csv(O/'followup.csv',index=False)
# illustrative exact test of zero-persistence exponential vs specified alternatives,
# conditional on independent initially non-outgrowth units; not an actual power calculation for animals.
pr=[]
for n,m in itertools.product((8,16,32,64),(2,3,5)):
 q0=f**(m-1);ks=np.arange(n+1);valid=ks[binom.sf(ks-1,n,q0)<=.05];cut=int(valid[0]) if len(valid) else n+1
 for p in (0.,f/4,f/2,3*f/4,f):
  s=(f-p)/(1-p);q=(p+(1-p)*s**m)/f
  pr.append(dict(n_conditional=n,horizon=m,persistent_fraction=p,critical_remaining=cut,null_tail=float(binom.sf(cut-1,n,q0)),scenario_rejection=float(binom.sf(cut-1,n,q))))
pd.DataFrame(pr).to_csv(O/'illustrative_exact_test.csv',index=False)
assert np.allclose([r['no_outgrowth'] for r in out if r['horizon']==1],f)
assert min(evaluate(sets['full factorial'])[0])==4
assert min(evaluate(sets['fixed demand / timing'])[0])<4
assert min(evaluate(chosen)[0])==4
assert min(evaluate(paired)[0])==4
print(pd.DataFrame(metrics).groupby('design').agg(n_types=('n_types','first'),worst_rank=('rank','min'),worst_singular=('min_singular','min')).to_string())
print(pd.DataFrame(rows).iloc[chosen].to_string(index=False))
