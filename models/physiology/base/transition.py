"""Candidate developmental transition sensor; not measured differentiation kinetics."""
from geometry import GuardedGeometry
from engine import Circuit,Params
from integrated import overlap_exact
from dataclasses import dataclass
@dataclass
class Sensor:
    z:float=0.
    drive:float=0.
    overlap:float=1.
class Transition(GuardedGeometry):
    def __init__(self,p=Params(),animal=1.,mode='gated',tau=2.,exponent=2.):
        super().__init__(p,animal=animal,power=2,scale=6.,taper=.6,tol=0.)
        self.sensors=[Sensor() for _ in self.L];self.mode=mode;self.tau=tau;self.exponent=exponent
    def injure(self,i=0,cut=5,controls=None):
        super().injure(i,cut,controls);self.sensors[i]=Sensor()
    def growth_request(self,l,v):
        i=next(i for i,x in enumerate(self.L) if x is l);s=self.shape[i];z=self.sensors[i]
        q=min(Circuit.growth_request(self,l,v),sum(max(0.,1-m) for m in l.mass[l.cut:]))
        if s.stage=='waiting':s.stage='blastema'
        if s.stage!='blastema':return q
        a,p=self.sources(l)
        if a not in (0.,1.) or p not in (0.,1.):raise ValueError('binary controls only')
        g=overlap_exact(s.width,s.animal,a,p);z.overlap=g
        competence=min(1.,q/(self.p.dt*self.p.growth),self.R[1]/(.65*self.p.dt*self.p.growth))
        if self.mode=='clock':z.drive=1.
        elif self.mode=='low_flux':z.drive=(1-min(1.,competence*g))**self.exponent
        elif self.mode=='field':z.drive=(1-g)**self.exponent
        elif self.mode=='gated':z.drive=float(min(a,p)>0)*competence*(1-g)**self.exponent
        else:raise ValueError(self.mode)
        remaining=max(0.,self.volume(l,s,s.target)-s.early_paid)
        return min(q*g,remaining) if min(a,p)>0 else 0.
    def step(self):
        prev=[sum(l.mass) for l in self.L]
        for z in self.sensors:z.drive=0.
        Circuit.step(self)
        for old,l,s,z in zip(prev,self.L,self.shape,self.sensors):
            dm=max(0.,sum(l.mass)-old)
            if s.stage=='blastema':
                s.early_paid+=dm
                s.width=s.animal*((s.initial/s.animal)**self.power+s.early_paid/self.coeff(l))**(1/self.power)
                z.z+=self.p.dt*z.drive/self.tau
                if z.z>=1.:s.stage='tiny';s.transition=self.t-l.start
            elif s.stage=='tiny':s.late_paid+=dm
            if l.phase=='complete':s.stage='complete' if s.stage=='tiny' else ('mass_cap_before_arrest' if s.stage=='blastema' else s.stage)
    def diagnostics(self,i=0):
        d=super().diagnostics(i);s=self.shape[i];z=self.sensors[i]
        d.update(sensor=z.z,overlap_at_last_blastema_step=z.overlap,stop_width=s.target,width_fraction=s.width/s.target if s.target else None)
        return d
