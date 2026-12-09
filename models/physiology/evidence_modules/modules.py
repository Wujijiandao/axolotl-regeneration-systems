"""Exploratory E23, E30, E34 modules on inherited ERKMemory; no molecular calibration."""
import sys,math
from pathlib import Path
from dataclasses import replace
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'reference_state'))
from neutral import BASE, ERKMemory, NeutralMixin

def relax(x,target,rate,dt):return target+(x-target)*math.exp(-rate*dt)
class EvidenceMixin:
 def __init__(self,*a,ct_strength=.7,ct_enabled=True,**kw):
  super().__init__(*a,**kw);self.ct_strength=ct_strength;self.ct_enabled=ct_enabled
  self.stress=[0.,0.];self.stress_input=[0.,0.];self.ct=[[1.,0.] for _ in self.L];self.ra=[[0.,0.,0.,0.] for _ in self.L];self.bound_error=0.
 def stimulus(self,kind):
  u={'handling':(1.,.12),'ACh':(1.,.12),'ACTH':(.1,1.),'AVT':(.1,1.),'amputation':(.35,1.)}[kind]
  self.stress_input=[x+y for x,y in zip(self.stress_input,u)]
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,controls);self.stimulus('amputation');self.ct[i][1]=0.;self.ra[i]=[0.,0.,0.,0.]
 def ablate_ct(self,i,fraction):
  assert 0<=fraction<=1
  self.ct[i][0]*=1-fraction # subset availability proxy, not excision of total mass
 def step(self):
  dt=self.p.dt
  for j,(kd,kc) in enumerate(((.35,.18),(.18,.09))):
   u=self.stress_input[j];x=self.stress[j]
   self.stress[j]=x*math.exp(-kc*dt)+u*(math.exp(-kc*dt)-math.exp(-kd*dt))/(kd-kc)
   self.stress_input[j]=u*math.exp(-kd*dt)
  for i,l in enumerate(self.L):
   c,z=self.ct[i];c=relax(c,1.,.045,dt);active=l.phase=='grow';z=relax(z,1. if active else 0.,.3*c if active else .3,dt);self.ct[i]=[c,z]
   cy,ra,prox,dist=self.ra[i];x=l.cut/12
   cy=relax(cy,.2+1.8*x if active else 0.,.7,dt)
   src=(.7+l.controls.get('ra_add',0.)) if active else 0.
   clearance=.2+cy*l.controls.get('cyp_activity',1.)
   ra=relax(ra,src/clearance,clearance,dt);frac=ra/(.75+ra)
   prox=relax(prox,frac if active else 0.,.5,dt);dist=relax(dist,1-frac if active else 0.,.5,dt)
   self.ra[i]=[cy,ra,prox,dist];self.bound_error=max(self.bound_error,max(0.,-c,c-1.,-z,z-1.))
  super().step()
 def growth_request(self,l,v):
  q=super().growth_request(l,v);i=next(i for i,x in enumerate(self.L) if x is l)
  return q*(1-self.ct_strength*(1-self.ct[i][0])) if self.ct_enabled else q
class EvidenceMemory(EvidenceMixin,ERKMemory):pass
class NeutralEvidenceMemory(NeutralMixin,EvidenceMemory):pass
