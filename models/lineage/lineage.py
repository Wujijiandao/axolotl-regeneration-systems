"""Lineage-constrained composition of paid growth; illustrative fractions, not histology."""
from pathlib import Path
import sys, math
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parents[1]/'models/cell_migration'))
from migration import MigrationMemory, MigrationScar, BASE
from neutral import KW
ALPHA=np.array([.50,.30,.10,.10]) # CT, myogenic, Schwann, epidermal
FATE=np.array([[.5,.5,0,0,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0]]) # cartilage, soft CT, muscle, Schwann, epidermal, CT precursor
TARGET=ALPHA@FATE
class LineageMixin:
    def __init__(self,*args,lineage_mode='limited',maturation_tau=4.,**kw):
        super().__init__(*args,**kw)
        assert lineage_mode in ('limited','compensated','pooled') and maturation_tau>0
        self.lineage_mode=lineage_mode;self.maturation_tau=maturation_tau
        self.composition=np.array([np.asarray(l.mass)[:,None,None]*ALPHA[None,:,None]*FATE[None,:,:] for l in self.L])
        self.max_mass_error=0.;self.max_forbidden=0.;self._check()
    def _check(self):
        err=np.max(np.abs(self.composition.sum(axis=(2,3))-np.array([l.mass for l in self.L])))
        self.max_mass_error=max(self.max_mass_error,float(err));assert err<1e-9 and self.composition.min()>-1e-12
        mask=FATE==0;mask[0,5]=False
        self.max_forbidden=max(self.max_forbidden,float(self.composition[:,:,mask].sum()))
        if self.lineage_mode!='pooled':assert self.max_forbidden<1e-10
    def availability(self,l):
        u=np.array([l.controls.get('lineage_'+k,1.) for k in ('ct','muscle','schwann','epidermis')]);assert np.all((u>=0)&(u<=1));return ALPHA*u
    def injure(self,i=0,cut=5,controls=None):
        super().injure(i,cut,controls);self.composition[i,cut:]=0.;self._check()
    def growth_request(self,l,v):
        q=super().growth_request(l,v);w=self.availability(l).sum()
        return q*w if self.lineage_mode=='limited' else q*float(w>0)
    def step(self):
        old=np.array([l.mass for l in self.L]);super().step()
        p=self.composition[:,:,0,5]*(-math.expm1(-self.p.dt/self.maturation_tau))
        self.composition[:,:,0,5]-=p;self.composition[:,:,0,0]+=p*.5;self.composition[:,:,0,1]+=p*.5
        delta=np.array([l.mass for l in self.L])-old;assert delta.min()>-1e-10
        for i,l in enumerate(self.L):
            w=self.availability(l);s=w.sum()
            if s==0:assert delta[i].max()<1e-12;continue
            frac=w/s
            if self.lineage_mode=='pooled':allocation=frac[:,None]*TARGET[None,:]
            else:
                allocation=frac[:,None]*FATE;allocation[0,:]=0.;allocation[0,5]=frac[0]
            self.composition[i]+=delta[i,:,None,None]*allocation[None,:,:]
        self._check()
    def composition_readout(self,i=0):
        l=self.L[i];c=self.composition[i,l.cut:].sum(axis=(0,1))/(12-l.cut)
        return dict(cartilage=c[0],soft_ct=c[1],muscle=c[2],schwann=c[3],epidermis=c[4],precursor=c[5],typed_coverage=float(np.minimum(c[:5],TARGET[:5]).sum()),composition_L1=float(np.abs(c-TARGET).sum()))
class LineageMemory(LineageMixin,MigrationMemory):pass
class LineageScar(LineageMixin,MigrationScar):pass
