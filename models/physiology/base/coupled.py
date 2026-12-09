"""Opt-in coupled successor; legacy engine remains frozen. AP width is not limb length.
A paid growth flux increments a dimensionless AP width. Overlap controls that same flux.
After a genuine field-dependent arrest, late growth uses inherited nerve/deficit control.
Conversion factor and stopping tolerance are uncalibrated. No claim of anatomical morphogenesis.
"""
from engine import Circuit,Params
from spatial import overlap,stop_width
from dataclasses import dataclass

@dataclass
class Shape:
    animal:float=1.; width:float=0.; stage:str='intact'; transition:float|None=None; gate:float=0.; early_paid:float=0.

class Coupled(Circuit):
    def __init__(self,p=Params(),animal=1.,mode='static',coupling=.25,rule='and',gate=True,tol=.015):
        super().__init__(p);self.shape=[Shape(animal=animal) for _ in self.L];self.mode=mode;self.coupling=coupling;self.rule=rule;self.gate=gate;self.tol=tol
    def injure(self,i=0,cut=5,controls=None):
        super().injure(i,cut,controls);a=self.shape[i].animal;self.shape[i]=Shape(animal=a,width=.5*a,stage='waiting')
    def sources(self,l):
        c=l.controls
        # Reduced cross-induction logic; not the full molecular loop; rescue input can replace absent endogenous source.
        p=max(c.get('posterior',1.)*c.get('dv_permit',1.),c.get('hh_add',0.))*c.get('hh_signal',1.)
        a=max(c.get('anterior',1.)*(p>0),c.get('fgf_add',0.))*c.get('fgf_signal',1.)
        return a,p
    def ports(self,l):
        v=super().ports(l);i=next(i for i,x in enumerate(self.L) if x is l);s=self.shape[i]
        if self.gate and s.stage in ('waiting','blastema') and l.phase=='grow':
            a,p=self.sources(l)
            if l.controls.get('context','limb')=='limb':
                g=overlap(s.width,s.animal,self.mode,a,p,self.rule,n=100)
                v['growth_gate']*=g
        return v
    def step(self):
        prev=[sum(l.mass) for l in self.L]
        for l,s in zip(self.L,self.shape):
            if l.phase=='grow' and s.stage=='waiting':s.stage='blastema'
            if s.stage=='blastema':
                a,p=self.sources(l);g=overlap(s.width,s.animal,self.mode,a,p,self.rule,n=100);s.gate=g
                # A missing source is failure, not successful differentiation; do not switch if no pair.
                if self.gate and a>0 and p>0 and self.rule=='and' and self.mode!='dynamic' and s.width>=stop_width(s.animal,self.mode)*(1-self.tol) and g<=.06:
                    s.stage='tiny';s.transition=self.t-l.start
        super().step()
        for old,l,s in zip(prev,self.L,self.shape):
            if s.stage in ('waiting','blastema') and l.phase in ('grow','complete'):
                dm=max(0.,sum(l.mass)-old);s.width+=self.coupling*dm;s.early_paid+=dm
            if l.phase=='complete' and s.stage in ('waiting','blastema'):s.stage='mass_cap_before_arrest'
            elif l.phase=='complete' and s.stage=='tiny':s.stage='complete'
    def spatial_row(self,i=0):
        s=self.shape[i];r=self.row(i);return dict(t=self.t,phase=r['phase'],spatial_stage=s.stage,width=s.width,arrest_time=s.transition,restored=r['restored'],early_paid=s.early_paid,ledger=max(map(abs,self.balance())))
