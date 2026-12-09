"""Candidate extension: PDGFR-sensitive CT arrival readiness, not cell mass."""
import math,sys
from pathlib import Path
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parents[1]/'models/physiology/integrated'))
from bridge import PermissiveMemory,BridgeScar,BASE
from neutral import KW
class MigrationMixin:
    def __init__(self,*args,migration='arrival',migration_tau=.5,**kwargs):
        super().__init__(*args,**kwargs)
        self.migration=migration; self.migration_tau=migration_tau; self.arrival=[1.]*len(self.L)
    def injure(self,i=0,cut=5,controls=None):
        super().injure(i,cut,controls);self.arrival[i]=0.
    def step(self):
        for i,l in enumerate(self.L):
            if l.phase in ('wound','blocked'):
                u=l.controls.get('pdgfr',1.);assert 0<=u<=1
                self.arrival[i]+=(1-self.arrival[i])*(-math.expm1(-u*self.p.dt/self.migration_tau))
        super().step()
    def ports(self,l):
        v=super().ports(l)
        if l.phase in ('wound','blocked'):
            i=next(i for i,x in enumerate(self.L) if x is l)
            if self.migration=='direct':v['permit']*=l.controls.get('pdgfr',1.)
            elif self.migration=='arrival':v['permit']*=self.arrival[i]
        return v
class MigrationMemory(MigrationMixin,PermissiveMemory):pass
class MigrationScar(MigrationMixin,BridgeScar):pass
