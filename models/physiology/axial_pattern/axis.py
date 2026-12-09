"""Reduced AP/DV signal dynamics on isolated vascular branch; not molecular calibration."""
import sys,math
from pathlib import Path
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'vascular'))
from isolated import VascularGeometry, BASE
from engine import Circuit
from integrated import overlap_exact
class AxisGeometry(VascularGeometry):
 def __init__(self,*args,rate=2.,gate='product',**kw):
  super().__init__(*args,**kw);self.rate=rate;self.gate=gate;self.sig=[[0.]*4 for _ in self.L]
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,controls);self.sig[i]=[0.]*4
 def signals(self,i):
  l=self.L[i];w,f,h,a=self.sig[i];z=l.controls
  return dict(WNT10B=w,FGF2=f,SHH=h,FGF8=a,HH=max(h,z.get('hh_add',0.))*z.get('hh_signal',1.),FGF8_effective=max(a,z.get('fgf_add',0.))*z.get('fgf_signal',1.))
 def step(self):
  g=-math.expm1(-self.rate*self.p.dt)
  for i,(l,s) in enumerate(zip(self.L,self.shape)):
   z=l.controls;active=l.phase=='grow' and s.stage in ('waiting','blastema');w,f,h,a=self.sig[i]
   wt=max(z.get('dorsal',1.)*z.get('dorsal_wnt10b',1.),z.get('wnt10b_add',0.))*z.get('wnt10b_signal',1.) if active else 0.
   ft=max(z.get('ventral',1.)*z.get('ventral_fgf2',1.),z.get('fgf2_add',0.))*z.get('fgf2_signal',1.) if active else 0.
   w+=g*(wt-w);f+=g*(ft-f)
   dv={'product':w*f,'min':min(w,f),'max':max(w,f)}[self.gate]
   ht=z.get('posterior',1.)*z.get('dv_permit',1.)*dv if active else 0.
   h+=g*(ht-h);hh=max(h,z.get('hh_add',0.))*z.get('hh_signal',1.)
   at=z.get('anterior',1.)*hh if active else 0.;a+=g*(at-a);self.sig[i]=[w,f,h,a]
  super().step()
 def growth_request(self,l,v):
  q=Circuit.growth_request(self,l,v);i=next(i for i,x in enumerate(self.L) if x is l);s=self.shape[i]
  if s.stage=='waiting':s.stage='blastema'
  if s.stage=='blastema':
   z=self.signals(i);gate=z['HH']*z['FGF8_effective'];rem=max(0.,self.volume(l,s,s.target)-s.early_paid)
   q=min(q*gate*overlap_exact(s.width,s.animal,1.,1.),rem)
  return min(q,sum(max(0.,1-m) for m in l.mass[l.cut:]))
