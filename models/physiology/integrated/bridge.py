"""E10/E30 bridge: ERK regulates CYP proxy, RA clearance and growth, no direct drug-to-growth edge."""
import sys,math
from pathlib import Path
from dataclasses import replace
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'evidence_modules'))
from modules import EvidenceMixin, EvidenceMemory, NeutralMixin, relax, BASE
from coupled37 import ERKScar
class BridgeMixin:
 def __init__(self,*a,bridge=True,bridge_strength=.5,**kw):
  super().__init__(*a,erk_cost=0.,**kw);self.bridge=bridge;self.bridge_strength=bridge_strength;self.eref=[0.]*len(self.L)
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,controls);self.eref[i]=0.
 def step(self):
  dt=self.p.dt;oldra=[v.copy() for v in self.ra]
  for i,l in enumerate(self.L):
   a,p=self.marker(i,l.cut-1);z=l.controls;active=l.phase=='grow' and self.shape[i].stage in ('waiting','blastema');native=max(p*z.get('posterior',1.),a);ant=z.get('anterior',1.);frac=native/max(1e-12,native+ant);x=l.cut/12
   target=(.2+.8*(x+frac)/2) if self.erk_coupling else (.2+.8*x)
   self.eref[i]=relax(self.eref[i],target if active else 0.,self.erk_rate,dt)
  super().step()
  if not self.bridge:return
  for i,l in enumerate(self.L):
   cy,ra,prox,dist=oldra[i];active=l.phase=='grow';z=l.controls
   target=.2+2.2*self.erk[i][0] if active else 0.
   cy=relax(cy,target,.7,dt);src=(.7+z.get('ra_add',0.)) if active else 0.;clear=.2+cy*z.get('cyp_activity',1.)
   ra=relax(ra,src/clear,clear,dt);f=ra/(.75+ra)
   self.ra[i]=[cy,ra,relax(prox,f if active else 0.,.5,dt),relax(dist,1-f if active else 0.,.5,dt)]
 def growth_request(self,l,v):
  q=super().growth_request(l,v);i=next(i for i,x in enumerate(self.L) if x is l)
  if self.shape[i].stage=='blastema' and self.eref[i]>1e-9:
   deficit=max(0.,min(1.,1-self.erk[i][0]/self.eref[i]));q*=1-self.bridge_strength*deficit
  return q
class BridgeMemory(BridgeMixin,EvidenceMemory):pass
class BridgeScar(BridgeMixin,EvidenceMixin,ERKScar):pass
class NeutralBridge(NeutralMixin,BridgeMemory):pass

class PermissiveMemory(BridgeMemory):
 """Separate RA abundance from competence to express patterning genes; exploratory."""
 def __init__(self,*a,permit=True,**kw):
  super().__init__(*a,**kw);self.permit=permit;self.prox_read=[0.]*len(self.L);self.dist_read=[0.]*len(self.L)
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,controls);self.prox_read[i]=self.dist_read[i]=0.
 def step(self):
  super().step()
  for i,l in enumerate(self.L):
   g=1. if not self.permit or self.eref[i]<=1e-9 else min(1.,max(0.,self.erk[i][0]/self.eref[i]));f=self.ra[i][1]/(.75+self.ra[i][1]);active=l.phase=='grow';self.prox_read[i]=relax(self.prox_read[i],g*f if active else 0.,.5,self.p.dt);self.dist_read[i]=relax(self.dist_read[i],g*(1-f) if active else 0.,.5,self.p.dt)
