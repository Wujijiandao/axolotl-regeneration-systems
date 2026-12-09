"""Candidate history-dependent wound inhibition, not a validated endogenous AREG law."""
import math
from geometry import GuardedGeometry
from engine import Params
BASE=Params(dt=.2,blastema_threshold=1.9749277618509202,vegf_mode='resolution',scar_mode='state-dependent',sen_mode='mediated',sen_clear='immune')
KW=dict(power=2,scale=6.,taper=.6,tol=.015)
class Fatigue(GuardedGeometry):
 def __init__(self,p=BASE,*,a=0.,b=0.,sensitivity=1.,kind='linear',knee=.65,slope=50.,gate_phase='early',**kw):
  super().__init__(p,**(KW|kw));self.a=a;self.b=b;self.sensitivity=sensitivity;self.kind=kind;self.knee=knee;self.slope=slope;self.records=[];self.gate_phase=gate_phase
 def features(self,i):
  l=self.L[i];d=l.support[l.cut-1][3];x=max(0.,(d-self.p.scar)/self.p.scar);u=self.ledger['growth'][0]/14.
  z=x if self.kind=='linear' else math.log1p(self.slope*max(0.,x-self.knee))
  return x,u,z
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,dict(controls or {}));l=self.L[i];x,u,z=self.features(i);dose=self.a*z+self.b*u;atten=math.exp(-self.sensitivity*dose);l.controls['history_quality']=atten
  self.records.append(dict(t=self.t,i=i,cut=cut,D_excess=x,paid_load=u,local_feature=z,dose=dose,quality=atten))

 def ports(self,l):
  c=l.controls;f=c.get('history_quality',1.)
  if f==1. or (self.gate_phase=='early' and l.phase not in ('wound','blocked')):return super().ports(l)
  old=c.get('areg_quality');c['areg_quality']=(1. if old is None else old)*f
  try:return super().ports(l)
  finally:
   if old is None:del c['areg_quality']
   else:c['areg_quality']=old
