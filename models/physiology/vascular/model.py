"""Exploratory spatial wound state and vascular dynamics; no biological calibration."""
import sys,math
from pathlib import Path
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'wound'))
from wound import Wound,BASE
class SpatialWound(Wound):
 def __init__(self,*args,length=.5,feedback=.08,clear=.012,**kw):
  super().__init__(*args,**kw);self.length=length;self.feedback=feedback;self.clear=clear;self.F=[[0.]*12 for _ in self.L];self.cutlog=[]
 def injure(self,i=0,cut=5,controls=None):
  old=self.F[i].copy();m=self.L[i].mass.copy();super().injure(i,cut,controls)
  self.F[i][cut:]=[0.]*(12-cut)
  self.cutlog.append(dict(t=self.t,limb=i,cut=cut,retained=sum(x*y for x,y in zip(old[:cut],m[:cut])),removed=sum(x*y for x,y in zip(old[cut:],m[cut:])),before=sum(x*y for x,y in zip(old,m)),surface_before=old[cut-1],surface_after=self.F[i][cut-1]))
 def competence(self,i):return 1-self.F[i][self.L[i].cut-1]
 def step(self):
  for i,l in enumerate(self.L):
   for j,mass in enumerate(l.mass):
    if mass<=0:continue
    m=l.support[j][1]*l.controls.get('immune',1.);f=self.F[i][j]
    w=l.W*math.exp(-abs(l.cut-1-j)/self.length) if l.phase=='wound' else 0.
    prod=w*(self.k*(2-m)+self.feedback*f);clear=self.clear*m;rate=prod+clear
    if rate:self.F[i][j]=prod/rate+(f-prod/rate)*math.exp(-rate*self.p.dt)
  super().step()
class VascularWound(SpatialWound):
 def __init__(self,*args,vascular_cost=.2,**kw):
  super().__init__(*args,**kw);self.V=[[1.]*12 for _ in self.L];self.vascular_cost=vascular_cost
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,controls);self.V[i][cut:]=[0.]*(12-cut)
 def ports(self,l):
  v=super().ports(l);i=next(j for j,x in enumerate(self.L) if x is l)
  density=sum(self.V[i][l.cut:])/(12-l.cut)
  v['vascular_density']=density;v['late']*=1-self.vascular_cost*(1-density)
  return v
 def step(self):
  super().step()
  for i,l in enumerate(self.L):
   if l.phase not in ('grow','complete'):continue
   target=l.controls.get('vascular',l.controls.get('vegf',1.))
   for j in range(l.cut,12):
    self.V[i][j]+=(min(1.,l.mass[j])*target-self.V[i][j])*(-math.expm1(-.12*self.p.dt))
