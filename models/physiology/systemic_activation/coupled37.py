"""Exploratory continuous scar remodeling and ERK AP/PD expression module. No molecular calibration."""
import sys,math
from pathlib import Path
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'positional_memory'))
from combined import Combined,BASE
from memory import MemoryGeometry
class ScarCoupled(Combined):
 def __init__(self,*args,scar_protect=1.,**kw):
  super().__init__(*args,**kw);self.scar_protect=scar_protect
 def step(self):
  # Correct inherited exponential scar clearance, without a phase latch.
  # D loss rate becomes d0*immune*(1-c*G) on surviving sites.
  if self.p.scar_mode!='state-dependent':raise ValueError('requires state-dependent scar clearance')
  for i,l in enumerate(self.L):
   if l.phase=='blocked':raise ValueError('no blocked state allowed')
   end=l.cut if l.phase in ('wound','grow') else 12
   for j in range(end):
    l.support[j][3]*=math.exp(self.p.scar_decay*self.p.dt*l.controls.get('immune',1.)*self.scar_protect*self.G[i][j])
  super().step()
class ERKMixin:
 def __init__(self,*args,erk_coupling=True,erk_rate=.8,erk_cost=.5,**kw):
  super().__init__(*args,**kw);self.erk_coupling=erk_coupling;self.erk_rate=erk_rate;self.erk_cost=erk_cost;self.erk=[[0.]*3 for l in self.L]
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,controls);self.erk[i]=[0.]*3
 def erk_readout(self,i):
  e,p,d=self.erk[i];return dict(ERK=e,posterior_expression=p,distal_expression=d,CYP26B1_proxy=d)
 def step(self):
  g=-math.expm1(-self.erk_rate*self.p.dt)
  for i,l in enumerate(self.L):
   a,p=self.marker(i,l.cut-1);z=l.controls;active=l.phase=='grow' and self.shape[i].stage in ('waiting','blastema');native=max(p*z.get('posterior',1.),a);ant=z.get('anterior',1.);frac=native/max(1e-12,native+ant);x=l.cut/12
   # AP context and PD level are not independent in coupled candidate.
   e0=(.2+.8*(x+frac)/2) if self.erk_coupling else (.2+.8*x)
   e,post,dist=self.erk[i];e+=g*((e0*z.get('erk_activity',1.) if active else 0.)-e)
   post+=g*((native*e if active else 0.)-post);dist+=g*((e if self.erk_coupling else x*z.get('erk_activity',1.)) if active else 0.)-g*dist
   self.erk[i]=[e,post,dist]
  super().step()
 def growth_request(self,l,v):
  q=super().growth_request(l,v);i=next(i for i,x in enumerate(self.L) if x is l)
  # Candidate independent growth effect of transient inhibitor; no impact on recruitment or permanent identity.
  if self.shape[i].stage=='blastema':q*=1-self.erk_cost*(1-l.controls.get('erk_activity',1.))
  return q
class ERKMemory(ERKMixin,MemoryGeometry):pass
class ERKScar(ERKMixin,ScarCoupled):pass
