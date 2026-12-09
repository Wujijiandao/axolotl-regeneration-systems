"""Hand2-like memory on paid tissue; marker proxy, not complete identity."""
import sys,math
from pathlib import Path
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'axial_pattern'))
from axis import AxisGeometry,BASE
class MemoryGeometry(AxisGeometry):
 def __init__(self,*a,write_rate=.6,threshold=.35,cross=.15,writer='threshold',**kw):
  super().__init__(*a,**kw);self.write_rate=write_rate;self.threshold=threshold;self.cross=cross;self.writer=writer
  self.memory_mass=[[[0.,m*.5] for m in l.mass] for l in self.L];self.error=0.;self.written=[0.]*len(self.L)
 def marker(self,i,j):
  m=self.L[i].mass[j];return tuple(x/(.5*m) if m>1e-12 else 0. for x in self.memory_mass[i][j])
 def injure(self,i=0,cut=5,controls=None):
  super().injure(i,cut,controls);self.memory_mass[i][cut:]=[[0.,0.] for _ in range(12-cut)];self.written[i]=0.
 def signals(self,i):
  z=super().signals(i);l=self.L[i];a,p=self.marker(i,l.cut-1);z.update(Hand2_A=a,Hand2_P=p,ectopic_SHH=z['SHH']*a/max(p,a,1e-15));return z
 def step(self):
  before=[l.mass.copy() for l in self.L];old=[]
  for i,l in enumerate(self.L):
   c=l.controls;old.append(c.get('posterior'));a,p=self.marker(i,l.cut-1);c['posterior']=max((1. if old[-1] is None else old[-1])*p,a)
  try:super().step()
  finally:
   for l,o in zip(self.L,old):
    if o is None:l.controls.pop('posterior',None)
    else:l.controls['posterior']=o
  for i,(l,s) in enumerate(zip(self.L,self.shape)):
   c=l.controls;active=l.phase=='grow' and s.stage=='blastema';hh=super().signals(i)['HH'];a,p=self.marker(i,l.cut-1)
   for j,(m0,m1) in enumerate(zip(before[i],l.mass)):
    if m1>m0:
     self.memory_mass[i][j][0]+=.5*(m1-m0)*a;self.memory_mass[i][j][1]+=.5*(m1-m0)*p
   if active:
    exposure=max(c.get('contact',self.cross)*hh,c.get('hh_add',0.)*c.get('hh_signal',1.))
    resp={'threshold':max(0.,(exposure-self.threshold)/(1-self.threshold)),'linear':exposure,'none':0.}[self.writer]
    f=-math.expm1(-self.write_rate*resp*self.p.dt)
    for j in range(l.cut-1,12):
     da=(.5*l.mass[j]-self.memory_mass[i][j][0])*f;self.memory_mass[i][j][0]+=da;self.written[i]+=da
   self.error=max(self.error,max(max(0.,-x,x-.5*m) for m,h in zip(l.mass,self.memory_mass[i]) for x in h))
