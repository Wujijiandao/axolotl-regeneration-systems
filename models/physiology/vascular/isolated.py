"""Separate vascular extension on the frozen GuardedGeometry baseline. No wound-state substitution."""
import math,json,csv,itertools
from dataclasses import replace
from functools import partial
from model import P,BASE
from geometry import GuardedGeometry
from fatigue import KW
from search import assess
from run_authority import test
class VascularGeometry(GuardedGeometry):
 def __init__(self,p=BASE,*,vascular_cost=.2,**kw):
  super().__init__(p,**(KW|kw));self.V=[[1.]*12 for _ in self.L];self.vascular_cost=vascular_cost
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,controls);self.V[i][cut:]=[0.]*(12-cut)
 def ports(self,l):
  v=super().ports(l);i=next(j for j,x in enumerate(self.L) if x is l);density=sum(self.V[i][l.cut:])/(12-l.cut)
  v['vascular_density']=density;v['late']*=1-self.vascular_cost*(1-density);return v
 def step(self):
  super().step()
  for i,l in enumerate(self.L):
   if l.phase not in ('grow','complete'):continue
   target=l.controls.get('vascular',l.controls.get('vegf',1.))
   for j in range(l.cut,12):self.V[i][j]+=(min(1.,l.mass[j])*target-self.V[i][j])*(-math.expm1(-.12*self.p.dt))
if __name__=='__main__':
 O=P/'results';reg=[];rows=[]
 for dt,cost in itertools.product((.2,.1),(0.,.1,.2,.5)):
  fac=partial(VascularGeometry,vascular_cost=cost);q,_,bal=assess(fac,dt=dt)
  extra=[test(fac,dt=dt,case=c) for c in ('normal','missing','missing_release','vegf','nerve','aa')]
  e=[extra[0]['stage']=='complete',extra[1]['stage']=='blastema',extra[2]['mid_stage']=='blastema' and extra[2]['stage']=='complete',*[x['stage']=='blastema' for x in extra[3:]]]
  reg.append(dict(dt=dt,cost=cost,pass42=sum(q.values()),failed=[k for k,v in q.items() if not v],pass6=sum(e),extra=e,balance=bal));print(reg[-1],flush=True)
  for case in ('control','vascular_only','partial_joint','full_joint','nonvascular_only'):
   c=fac(replace(BASE,dt=dt));c.injure();c.advance(3);l=c.L[0];l.controls.update({'control':{},'vascular_only':{'vascular':.2},'partial_joint':{'vascular':.2,'vegf':.7},'full_joint':{'vascular':.2,'vegf':0.},'nonvascular_only':{'vascular':1.,'vegf':0.}}[case])
   for t in (11,22,70,150):
    c.advance(t-c.t);rows.append(dict(dt=dt,cost=cost,case=case,t=t,phase=l.phase,completion=l.completed_at,restored=c.row()['restored'],V=c.ports(l)['vascular_density'],balance=max(map(abs,c.balance()))))
  (O/'isolated_regression.json').write_text(json.dumps(reg,indent=2))
  with (O/'isolated_vascular.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
