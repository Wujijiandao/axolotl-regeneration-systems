"""Continuous wound competence candidate, not a measured epithelial state."""
from pathlib import Path
import sys, math
from dataclasses import replace
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'recovery'))
from recovery import Recovery,BASE
class Wound(Recovery):
 def __init__(self,p=BASE,*,k=.1,shape=1,dynamic=False,**kw):
  super().__init__(replace(p,latch=False,window=math.inf),**kw);self.k=k;self.order=shape;self.dynamic=dynamic;self.clock=[0.]*len(self.L)
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,controls);self.clock[i]=0.
 def competence(self,i):
  x=self.k*self.clock[i];return math.exp(-x)*(1+x if self.order==2 else 1.)
 def ports(self,l):
  i=next(j for j,x in enumerate(self.L) if x is l);c=l.controls;old=c.get('history_quality',1.)
  if self.dynamic and l.phase=='wound':
   d,u,z=self.features(i);c['history_quality']=math.exp(-self.sensitivity*(self.a*z+self.b*u))
  try:v=super().ports(l)
  finally:c['history_quality']=old
  if l.phase=='wound':v['permit']*=self.competence(i)
  return v
 def step(self):
  active=[l.phase=='wound' for l in self.L];before=[l.W for l in self.L];super().step()
  for i,l in enumerate(self.L):
   if active[i]:self.clock[i]+=.5*(before[i]+l.W)*self.p.dt
