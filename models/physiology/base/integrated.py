"""Geometry allocation bridge; uncalibrated, not anatomical prediction."""
from engine import Circuit,Params
from dataclasses import dataclass
from spatial import stop_width
import math

def overlap_exact(L,animal,a=1.,p=1.):
    lam=.5*animal
    if min(a,p)<=0:return 0.
    def exc(g):
        z=math.sinh(L/lam)/(2*g)
        return 0. if z<=1 else lam*math.acosh(z)
    return max(0.,1-(exc(a)+exc(p))/L)

@dataclass
class Shape:
    animal:float=1.;width:float=0.;initial:float=0.;target:float=0.;stage:str='intact';transition:float|None=None;early_paid:float=0.;budget:float=0.;conversion:float=0.;late_paid:float=0.

class Integrated(Circuit):
    def __init__(self,p=Params(),animal=1.,fraction=.35,law='overlap',tol=.015,geometry='fraction',coupling=.25):
        super().__init__(p);self.shape=[Shape(animal=animal) for _ in self.L];self.fraction=fraction;self.law=law;self.tol=tol;self.geometry=geometry;self.coupling=coupling
    def injure(self,i=0,cut=5,controls=None):
        super().injure(i,cut,controls);a=self.shape[i].animal;initial=.5*a;target=stop_width(a,'static')*(1-self.tol);budget=self.fraction*(12-sum(self.L[i].mass));k=(target-initial)/budget
        if self.geometry=='fixed':k=self.coupling;budget=(target-initial)/k
        self.shape[i]=Shape(animal=a,width=initial,initial=initial,target=target,stage='waiting',budget=budget,conversion=k)
    def sources(self,l):
        c=l.controls;p=max(c.get('posterior',1.)*c.get('dv_permit',1.),c.get('hh_add',0.))*c.get('hh_signal',1.);a=max(c.get('anterior',1.)*(p>0),c.get('fgf_add',0.))*c.get('fgf_signal',1.);return a,p
    def growth_request(self,l,v):
        q=super().growth_request(l,v);i=next(i for i,x in enumerate(self.L) if x is l);s=self.shape[i]
        if s.stage=='waiting':s.stage='blastema'
        if s.stage!='blastema':return q
        a,p=self.sources(l)
        if min(a,p)<=0:return 0.
        if (a,p)!=(1.,1.):raise ValueError('binary source controls only')
        g=overlap_exact(s.width,s.animal,a,p)
        gate={'overlap':g,'sqrt':math.sqrt(g),'permission':float(g>0),'saturating':2*g/(1+g)}[self.law]
        return min(q*gate,max(0.,(s.target-s.width)/s.conversion))
    def step(self):
        prev=[sum(l.mass) for l in self.L];super().step()
        for old,l,s in zip(prev,self.L,self.shape):
            dm=max(0.,sum(l.mass)-old)
            if s.stage=='blastema':
                s.early_paid+=dm;s.width+=s.conversion*dm
                if dm>0 and s.width>=s.target-1e-10:
                    s.stage='tiny';s.transition=self.t-l.start
            elif s.stage=='tiny':s.late_paid+=dm
            if l.phase=='complete':s.stage='complete' if s.stage=='tiny' else ('mass_cap_before_arrest' if s.stage=='blastema' else s.stage)
    def diagnostics(self,i=0):
        s=self.shape[i];l=self.L[i];return dict(stage=s.stage,width=s.width,transition=s.transition,early_paid=s.early_paid,late_paid=s.late_paid,restored=self.row(i)['restored'],ledger=max(map(abs,self.balance())),allocation_error=abs(s.early_paid+s.late_paid-sum(l.mass[l.cut:])) if l.phase!='intact' else 0.)
