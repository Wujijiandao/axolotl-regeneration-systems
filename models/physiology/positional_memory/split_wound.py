"""Two-process wound hypothesis: basal maturation and severe immune-deficit memory."""
import sys,math
from pathlib import Path
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'vascular'))
from model import SpatialWound,BASE
class SplitWound(SpatialWound):
 def __init__(self,*a,deposit=.3,gclear=.002,power_deficit=4,**kw):
  super().__init__(*a,**kw);self.deposit=deposit;self.gclear=gclear;self.power_deficit=power_deficit;self.G=[[0.]*12 for l in self.L];self.gcut=[];self.bounds=0.
 def injure(self,i=0,cut=5,controls=None):
  old=self.G[i].copy();m=self.L[i].mass.copy();super().injure(i,cut,controls);self.G[i][cut:]=[0.]*(12-cut)
  self.gcut.append(abs(sum(x*y for x,y in zip(old,m))-sum(x*y for x,y in zip(old[:cut],m[:cut]))-sum(x*y for x,y in zip(old[cut:],m[cut:]))))
 def competence(self,i):
  return super().competence(i)*(1-self.G[i][self.L[i].cut-1])
 def step(self):
  for i,l in enumerate(self.L):
   for j,mass in enumerate(l.mass):
    if mass<=0:continue
    m=l.support[j][1]*l.controls.get('immune',1.);w=l.W*math.exp(-abs(l.cut-1-j)/self.length) if l.phase=='wound' else 0.
    g=self.G[i][j];a=self.deposit*w*max(0.,1-m)**self.power_deficit;b=self.gclear*m;r=a+b
    if r:self.G[i][j]=a/r+(g-a/r)*math.exp(-r*self.p.dt)
    self.bounds=max(self.bounds,max(0.,-self.G[i][j],self.G[i][j]-1))
  super().step()
