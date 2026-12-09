"""Independent reduced geometry; no early fraction of deficit in width-mass map.
Dimensionless hypotheses; not calibrated physical volume. Late target inherited.
"""
from integrated import Integrated,Shape,overlap_exact
from engine import Circuit,Params
from spatial import stop_width

class Geometry(Integrated):
    def __init__(self,p=Params(),animal=1.,scale=4.,power=3,taper=0.,tol=.015):
        super().__init__(p,animal=animal,tol=tol);self.scale=scale;self.power=power;self.taper=taper
    def coeff(self,l):
        return self.scale*(1-self.taper*l.cut/12)**2
    def injure(self,i=0,cut=5,controls=None):
        Circuit.injure(self,i,cut,controls);a=self.shape[i].animal
        self.shape[i]=Shape(animal=a,width=.5*a,initial=.5*a,target=stop_width(a,'static')*(1-self.tol),stage='waiting')
    def volume(self,l,s,w):
        return self.coeff(l)*((w/s.animal)**self.power-(s.initial/s.animal)**self.power)
    def growth_request(self,l,v):
        q=Circuit.growth_request(self,l,v);s=self.shape[next(i for i,x in enumerate(self.L) if x is l)]
        if s.stage=='waiting':s.stage='blastema'
        if s.stage!='blastema':return q
        a,p=self.sources(l)
        if min(a,p)<=0:return 0.
        if (a,p)!=(1.,1.):raise ValueError('binary controls only')
        remaining=max(0.,self.volume(l,s,s.target)-s.early_paid)
        return min(q*overlap_exact(s.width,s.animal,a,p),remaining)
    def step(self):
        prev=[sum(l.mass) for l in self.L];Circuit.step(self)
        for old,l,s in zip(prev,self.L,self.shape):
            dm=max(0.,sum(l.mass)-old)
            if s.stage=='blastema':
                s.early_paid+=dm
                s.width=s.animal*((s.initial/s.animal)**self.power+s.early_paid/self.coeff(l))**(1/self.power)
                if dm>0 and s.width>=s.target-1e-10:s.stage='tiny';s.transition=self.t-l.start
            elif s.stage=='tiny':s.late_paid+=dm
            if l.phase=='complete':s.stage='complete' if s.stage=='tiny' else ('mass_cap_before_arrest' if s.stage=='blastema' else s.stage)
    def diagnostics(self,i=0):
        d=super().diagnostics(i);l=self.L[i];s=self.shape[i]
        d.update(predicted_early_mass=self.volume(l,s,s.target),geometry_error=abs(s.early_paid-self.volume(l,s,s.width)),initial_deficit=l.removed,completion=l.completed_at)
        return d

class GuardedGeometry(Geometry):
    """Reject cuts outside represented tissue; restrict paid growth to fillable sites.
    Not a model of partial-volume cut surfaces or retained gaps.
    """
    def injure(self,i=0,cut=5,controls=None):
        if not 1<=cut<=11:raise ValueError('cut index outside model')
        l=self.L[i]
        if l.mass[cut]<=1e-10 or any(m<1-1e-10 for m in l.mass[:cut]):
            raise ValueError('cut outside represented contiguous tissue or retained tissue incomplete')
        super().injure(i,cut,controls)
    def growth_request(self,l,v):
        return min(super().growth_request(l,v),sum(max(0.,1-m) for m in l.mass[l.cut:]))
