"""Candidate source-density coupling on frozen v4.2.5 lineage and AP models."""
from pathlib import Path
import sys
P=Path(__file__).resolve().parent
ROOT=P.parents[1]
sys.path.insert(0,str(ROOT/'models/lineage'))
from lineage import *
class CarrierMixin:
    def __init__(self,*args,carrier='density',**kw):
        super().__init__(*args,**kw)
        assert carrier in ('density','identity_only')
        self.carrier=carrier
    def carrier_density(self,i):
        j=self.L[i].cut-1
        return float(np.clip(self.composition[i,j,0,:].sum()/ALPHA[0],0.,1.))
    def step(self):
        saved=[]
        for i,l in enumerate(self.L):
            g=self.carrier_density(i) if self.carrier=='density' else 1.
            for key in ('dv_permit','anterior'):
                old=l.controls.get(key);saved.append((l,key,old))
                l.controls[key]=(1. if old is None else old)*g
        try:super().step()
        finally:
            for l,key,old in saved:
                if old is None:l.controls.pop(key,None)
                else:l.controls[key]=old
    def carrier_readout(self,i):
        j=self.L[i].cut-1
        a,p=self.marker(i,j);ct=float(self.composition[i,j,0,:].sum())
        return dict(density=self.carrier_density(i),CT_mass=ct,Hand2_A=a,Hand2_P=p,CT_marker_A=.5*ct*a,CT_marker_P=.5*ct*p)
class CarrierMemory(CarrierMixin,LineageMemory):pass
class CarrierScar(CarrierMixin,LineageScar):pass
