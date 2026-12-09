"""Exploratory conservative spatial bridge on frozen v4.2.7. Not calibrated anatomy.
Reduced transverse finite volume fields, conditional length-to-mass mapping, no recycling.
"""
from pathlib import Path
import sys,json,itertools,hashlib
import numpy as np,pandas as pd
from scipy.linalg import solve_banded
from concurrent.futures import ProcessPoolExecutor
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'models/positional_carrier'))
from run_carrier import fac,CLS,BASE,replace,KW
F=pd.read_csv(ROOT/'data/model_inputs/skeletal_fit_parameters.csv');F=F[(F.held_dpa==-1)&(F.model=='feedback')].set_index('readout').loc['calcified_length']
def frac(delta,s):return delta*(1+s*(1-delta))
def field(src,sink,diff):
 n=len(src);a=diff*n*n;ab=np.zeros((3,n));ab[1]=sink+2*a;ab[1,[0,-1]]-=a;ab[0,1:]=-a;ab[2,:-1]=-a
 return solve_banded((1,1),ab,src)
class Bridge:
 def __init__(self,*a,n=12,slope=0.,scale=1.,mode='coupled',region='dia',pattern='localized',**kw):
  super().__init__(*a,**kw);self.n=n;self.slope=slope;self.length_scale=scale;self.mode=mode;self.region=region;self.pattern=pattern
  self.spct=np.repeat(self.composition[:,:,0,:][:,:,[0,1,5]][:,:,:,None]/n,n,axis=3);self.debt=np.zeros((4,12,n));self.sites={};self.loss=self.rep=self.removed=self.err=self.serr=self.ferr=self.rerr=0.;self.req=np.zeros_like(self.debt);self.rf=0.;self.initial=sum(sum(l.mass) for l in self.L);self.x=(np.arange(n)+.5)/n
 def check(self):
  c=float(np.max(abs(self.spct.sum(axis=3)-self.composition[:,:,0,:][:,:,[0,1,5]])));m=abs(sum(sum(l.mass) for l in self.L)-self.initial+self.removed+self.loss-self.ledger['growth'][0]);self.serr=max(self.serr,c);self.err=max(self.err,m);assert c<2e-9 and m<2e-8 and self.spct.min()>-1e-10 and self.debt.min()>-1e-10,(c,m);self._check()
 def injure(self,i=0,cut=5,controls=None):
  self.removed+=sum(self.L[i].mass[cut:]);super().injure(i,cut,controls);self.spct[i,cut:]=0.;self.debt[i,cut:]=0.
  for key in list(self.sites):
   if key[0]==i and key[1]>=cut-1:del self.sites[key]
  delta=np.full(self.n,float(F['amp_'+self.region])*self.length_scale)
  if self.pattern in ('localized','uniform_alloc'):delta*=1+.55*np.cos(np.pi*self.x)
  delta=np.clip(delta,0,.99);orig=self.spct[i,cut-1,0].copy();w=orig*delta;w=w/max(w.mean(),1e-30);self.sites[i,cut-1]=dict(t=self.t,orig=orig,delta=delta,weights=w,d=np.ones(self.n),o=np.zeros(self.n),prev=np.zeros(self.n));self.check()
 def growth_request(self,l,v):
  q=super().growth_request(l,v);return q if self.mode=='off' else min(q,sum(max(0.,1.-m) for m in l.mass[l.cut:]))
 def take(self,req,kind):
  if kind!='growth' or self.mode=='off':return super().take(req,kind)
  a=float(self.req.sum());self.rf=super().take([req[0]+a,req[1]+.65*a],kind);return self.rf
 def resorb(self):
  if self.mode in ('off','spatial_only'):return
  dt=self.p.dt
  for (i,j),z in self.sites.items():
   h=(max(0.,self.t+dt-z['t']-float(F.delay))-max(0.,self.t-z['t']-float(F.delay)))*float(F.rate)
   if h<=0:continue
   d,o=z['d'],z['o'];q=field(d*z['weights'],np.ones(self.n),.008);dh=d*np.exp(-.5*h*o);qh=field(dh*z['weights'],np.ones(self.n),.008);oh=o*np.exp(-.5*h)+q*(-np.expm1(-.5*h));dn=d*np.exp(-h*oh);on=o*np.exp(-h)+qh*(-np.expm1(-h))
   new=z['orig']*frac(z['delta']*(1-dn),self.slope);rem=new-z['prev'];assert rem.min()>-1e-12 and np.all(rem<=self.spct[i,j,0]+1e-10);z.update(d=dn,o=on,prev=new);self.spct[i,j,0]-=rem;v=float(rem.sum());self.composition[i,j,0,0]-=v;oldm=self.L[i].mass[j];self.L[i].mass[j]-=v;self.memory_mass[i][j]=[h*self.L[i].mass[j]/oldm for h in self.memory_mass[i][j]];self.debt[i,j]+=rem;self.loss+=v
 def step(self):
  dt=self.p.dt;self.resorb();self.req.fill(0.);self.rf=0.
  if self.mode in ('coupled','no_carrier'):
   for i,l in enumerate(self.L):
    if not self.debt[i,:l.cut].any():continue
    v=self.ports(l);gate=max(0.,min(1.,v['late']*v['translation']));d=self.debt[i,:l.cut];self.req[i,:l.cut]=d*min(1.,getattr(self,'stump_repair_rate',.035)*gate*dt/max(d.sum(),1e-30))
  old=self.composition[:,:,0,5].copy();super().step()
  p=self.spct[:,:,2,:]*(-np.expm1(-dt/self.maturation_tau));self.spct[:,:,2,:]-=p;self.spct[:,:,0,:]+=p*.5;self.spct[:,:,1,:]+=p*.5
  add=self.composition[:,:,0,5]-old*np.exp(-dt/self.maturation_tau)
  for i,j in zip(*np.where(add>1e-13)):
   if self.mode=='off' or self.pattern in ('uniform','uniform_alloc'):w=np.ones(self.n)/self.n
   else:
    src=(self.x>=.75).astype(float)*max(0.,self.signals(i)['SHH']);sink=1+10*self.spct[i,j,0]*self.n;f=field(src,sink,.01);self.ferr=max(self.ferr,abs(float((sink*f).sum()-src.sum())));w=.05+f/max(f.max(),1e-8);w/=w.sum()
   self.spct[i,j,2]+=add[i,j]*w
  rep=self.req*self.rf
  for i,j in zip(*np.where(rep.sum(axis=2)>0)):
   a=rep[i,j];v=float(a.sum());self.spct[i,j,2]+=a;self.composition[i,j,0,5]+=v;a0,p0=self.marker(i,j);self.L[i].mass[j]+=v;self.memory_mass[i][j][0]+=.5*v*a0;self.memory_mass[i][j][1]+=.5*v*p0
  self.debt-=rep;self.rep+=float(rep.sum());self.check();self.rerr=max(self.rerr,max(map(abs,self.balance())))
 def metrics(self):
  l=self.L[0];m=self.L[1];j=l.cut-1
  return dict(mass=sum(l.mass),distal=sum(l.mass[l.cut:])/(12-l.cut),other=sum(m.mass[m.cut:])/(12-m.cut),carrier=self.carrier_density(0),ct=float(self.composition[0,j,0,:].sum()),cart=float(self.spct[0,j,0].sum()),cv=float(np.std(self.spct[0,j,0])/max(1e-15,np.mean(self.spct[0,j,0]))),SHH=self.signals(0)['SHH'],aa=self.R[0],gross=self.ledger['growth'][0],loss=self.loss,repair=self.rep,debt=float(self.debt.sum()))
def task(a):
 k,dt,n,s,scale,u,mode,r,p=a;kw=dict(vascular_cost=.1,rate=5.) if k=='memory' else dict(KW,sensitivity=0.);C=type('Coupled',(Bridge,CLS[k]),{})
 x=C(replace(BASE,dt=dt,supply=u),**kw,migration='arrival' if k=='scar' else 'direct',lineage_mode='limited',carrier='identity_only' if mode=='no_carrier' else 'density',n=n,slope=s,scale=scale,mode=mode,region=r,pattern=p)
 x.injure(0,5,{});x.injure(1,5,{});x.advance(75);m1=x.metrics();
 if x.L[0].mass[7]<=1e-10 or any(m<1-1e-10 for m in x.L[0].mass[:7]):
  return dict(zip(('kind','dt','n','slope','scale','supply','mode','region','pattern'),a),**{'first_'+k:v for k,v in m1.items()},eligible=False,mass_error=x.err,spatial_error=x.serr,resource_error=x.rerr,field_error=x.ferr)
 x.injure(0,7,{});m0=x.metrics();peak=0.;low=1.;mid=None
 for j in range(round(100/dt)):
  x.step();peak=max(peak,x.signals(0)['SHH']);low=min(low,x.carrier_density(0))
  if j+1==round(20/dt):mid=x.metrics()
 m2=x.metrics();x.check();return dict(zip(('kind','dt','n','slope','scale','supply','mode','region','pattern'),a),**{'first_'+k:v for k,v in m1.items()},**{'initial2_'+k:v for k,v in m0.items()},**{'day20_'+k:v for k,v in mid.items()},**{'second_'+k:v for k,v in m2.items()},eligible=True,peakSHH2=peak,mincarrier2=low,mass_error=x.err,spatial_error=x.serr,resource_error=x.rerr,field_error=x.ferr)
def base(k,u):
 r=task((k,.2,12,0.,1.,u,'off','dia','uniform'));x=fac(k,'arrival' if k=='scar' else 'direct',mode='limited')(replace(BASE,dt=.2,supply=u));x.injure(0,5,{});x.injure(1,5,{});x.advance(75);v=[sum(x.L[0].mass),x.ledger['growth'][0],x.R[0]];
 if not r['eligible']:
  assert x.L[0].mass[7]<=1e-10 or any(m<1-1e-10 for m in x.L[0].mass[:7]);return max(abs(np.array(v)-np.array([r['first_mass'],r['first_gross'],r['first_aa']])))
 x.injure(0,7,{});x.advance(100);v+=[sum(x.L[0].mass),x.ledger['growth'][0],x.R[0]];return max(abs(np.array(v)-np.array([r['first_mass'],r['first_gross'],r['first_aa'],r['second_mass'],r['second_gross'],r['second_aa']])))
if __name__=='__main__':
 tasks=[(k,.2,12,s,1.,u,m,'dia','localized') for k,u,s,m in itertools.product(('scar','memory'),(.25,1.),(-.5,0.,.5),('coupled','loss_only'))]
 tasks += [('scar',.2,12,0.,1.,u,m,r,p) for u,m,r,p in itertools.product((.25,1.),('coupled','spatial_only'),('dia','epi'),('uniform','localized')) if not(m=='coupled' and r=='dia' and p=='localized')]
 tasks += [('scar',dt,n,0.,1.,.25,'coupled','dia','localized') for dt,n in ((.1,12),(.2,24),(.1,24),(.05,24))]
 tasks += [('scar',.2,12,0.,s,.25,'coupled','dia','localized') for s in (.5,1.5)]
 tasks += [('scar',.2,12,0.,1.,u,m,'dia',p) for u,m,p in itertools.product((.25,1.),('coupled','no_carrier'),('uniform_alloc','localized')) if not(m=='coupled' and p=='localized')]
 with ProcessPoolExecutor(max_workers=6) as ex:rows=list(ex.map(task,tasks));refs=list(ex.map(base,*zip(*list(itertools.product(('scar','memory'),(.25,1.))))))
 q=pd.DataFrame(rows);q.to_csv(HERE/'coupled_results.csv',index=False);qa=dict(conditions=len(q),baseline_checks=len(refs),baseline_max_endpoint_difference=max(refs),**{k:float(q[k].max()) for k in ('mass_error','spatial_error','resource_error','field_error')},scope='Reduced transverse spatial proxy with inherited engine; no full PDE or biological calibration. Conditional geometry; no recycling. Comparison of selected baseline endpoints, not full regression.')
 (HERE/'coupled_qa.json').write_text(json.dumps(qa,indent=2));print(qa);print(q[(q.kind=='scar')&(q.slope==0)&(q.supply==.25)][['dt','n','scale','mode','region','pattern','first_mass','initial2_carrier','day20_carrier','day20_distal','second_mass','second_gross','second_loss','second_repair','second_debt','peakSHH2']].to_string(index=False))
