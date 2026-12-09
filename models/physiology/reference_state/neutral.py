import sys,csv,json,itertools,math
from pathlib import Path
from dataclasses import replace
from functools import partial
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'systemic_activation'))
from coupled37 import BASE,ERKMemory,ERKScar
from search import assess
from run_authority import test
fit=next(r for r in csv.DictReader((P.parent/'recovery/results/recovery_fit.csv').open()) if r['interval']=='70.0' and r['half']=='inf');b,sigma=map(float,(fit['b'],fit['sigma']));k=json.loads((P.parent/'wound/results/qa.json').read_text())['calibration_k']['1']
KW=dict(k=k,length=.5,a=0.,b=b,dynamic=True,feedback=0.,deposit=.3,vascular_cost=.1,rate=5.,scar_protect=1.)
REF={'pituitary_impairment','partial_hormone_rescue','PRLR_pattern_proxy'}
class NeutralMixin:
 def __init__(self,p=BASE,**kw):super().__init__(replace(p,endocrine_branch=False,endocrine_early=False),**kw)
 def ports(self,l):
  c=l.controls;old=c.pop('softness',None)
  try:return super().ports(l)
  finally:
   if old is not None:c['softness']=old
class NeutralMemory(NeutralMixin,ERKMemory):pass
class NeutralScar(NeutralMixin,ERKScar):pass
if __name__=='__main__':
 rows=[]
 for dt,cls in itertools.product((.2,.1),(NeutralMemory,NeutralScar)):
  fac=partial(cls,**(dict(vascular_cost=.1,rate=5.) if cls is NeutralMemory else dict(KW,sensitivity=0.)))
  q,_,bal=assess(fac,dt=dt);y=[test(fac,dt=dt,case=z) for z in ('normal','missing','missing_release','vegf','nerve','aa')];ex=[y[0]['stage']=='complete',y[1]['stage']=='blastema',y[2]['mid_stage']=='blastema' and y[2]['stage']=='complete',*[u['stage']=='blastema' for u in y[3:]]];r=dict(dt=dt,branch=cls.__name__,strict_pass=sum(q.values())+sum(ex),strict_total=len(q)+len(ex),eligible_pass=sum(v for key,v in q.items() if key not in REF)+sum(ex),eligible_total=len(q)-len(REF)+len(ex),failed=[key for key,v in q.items() if not v],excluded_reference=sorted(REF),extra=ex,balance=bal,checks=q);rows.append(r);(P/'results/neutral_regression.json').write_text(json.dumps(rows,indent=2));print(r,flush=True)
