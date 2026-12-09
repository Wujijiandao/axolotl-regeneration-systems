"""v4.3.7: v4.2.11-style conservative transverse precursor transport on v4.3.6.
First-cycle-only transport intervention, common second-cycle dynamics. Illustrative.
"""
from coupled_remodeling import *
from scipy.fft import dct,idct
class Transport(Bridge):
 def __init__(self,*a,transport='off',**kw):
  super().__init__(*a,**kw);self.transport=transport;self.trans_error=0.;self.trans_min=0.;self.trans_steps=0;self.peak_trans_cv=0.;self.stump_repair_rate=.035
 def step(self):
  super().step()
  if self.transport=='off':return
  n=self.n; i,j=np.where(self.spct[:,:,2,:].sum(axis=2)>1e-13)
  if not len(i):return
  m=self.spct[i,j,2,:]*n;old=m.sum(axis=1);w=(.6+.8*np.clip(np.array([self.L[a].mass[b] for a,b in zip(i,j)]),0,1))[:,None]
  eig=4*n*n*np.sin(np.pi*np.arange(n)/(2*n))**2;D=.0004;ell=.075;ps=.25;chi=.12 if self.transport=='attraction' else 0.;t=0.
  while t<self.p.dt-1e-14:
   density=m/w;v=idct(dct(density/(1+density/ps),norm='ortho',axis=-1)/(1+ell**2*eig[None,:]/w**2),norm='ortho',axis=-1)
   vel=chi*np.diff(v,axis=1)*n/w**2
   flux=-D*n/w**2*np.diff(m,axis=1)+np.maximum(vel,0)*m[:,:-1]+np.minimum(vel,0)*m[:,1:]
   lim=2*D*n*n/float(w.min())**2+2*n*float(np.max(abs(vel)));h=min(self.p.dt-t,.45/max(lim,1e-12));dm=np.zeros_like(m);dm[:,:-1]-=n*flux;dm[:,1:]+=n*flux;m+=h*dm;t+=h;self.trans_steps+=1
   self.trans_min=min(self.trans_min,float(m.min()));assert m.min()>-1e-10
  self.trans_error=max(self.trans_error,float(max(abs(m.sum(axis=1)-old))/n));assert self.trans_error<1e-10
  self.spct[i,j,2,:]=m/n;self.peak_trans_cv=max(self.peak_trans_cv,float(np.max(m.std(axis=1)/np.maximum(m.mean(axis=1),1e-15))));self.check()
def run(a):
 kind,dt,n,u,tr,repair,carrier=a;kw=dict(vascular_cost=.1,rate=5.) if kind=='memory' else dict(KW,sensitivity=0.);C=type('Spatial',(Transport,CLS[kind]),{})
 x=C(replace(BASE,dt=dt,supply=u),**kw,migration='arrival' if kind=='scar' else 'direct',lineage_mode='limited',carrier='density' if carrier else 'identity_only',n=n,slope=0.,scale=1.,mode='coupled',region='dia',pattern='localized',transport=tr)
 x.injure(0,5,{});x.injure(1,5,{});x.advance(75);m1=x.metrics();x.transport='off';x.stump_repair_rate=repair
 assert x.L[0].mass[7]>1e-10 and all(m>=1-1e-10 for m in x.L[0].mass[:7]);x.injure(0,7,{});m0=x.metrics();low=1.;peak=0.;mid=None
 for j in range(round(100/dt)):
  x.step();low=min(low,x.carrier_density(0));peak=max(peak,x.signals(0)['SHH'])
  if j+1==round(20/dt):mid=x.metrics()
 m2=x.metrics();return dict(zip(('kind','dt','n','supply','transport','repair_rate_second','carrier_feedback'),a),**{'first_'+k:v for k,v in m1.items()},**{'initial2_'+k:v for k,v in m0.items()},**{'day20_'+k:v for k,v in mid.items()},**{'second_'+k:v for k,v in m2.items()},mincarrier2=low,peakSHH2=peak,loss2=m2['loss']-m1['loss'],transport_error=x.trans_error,transport_min=x.trans_min,transport_steps=x.trans_steps,peak_trans_cv=x.peak_trans_cv,mass_error=x.err,spatial_error=x.serr,resource_error=x.rerr,field_error=x.ferr)
if __name__=='__main__':
 tasks=[('scar',.2,12,u,t,r,True) for u,t,r in itertools.product((.25,1.),('off','diffusion','attraction'),(.035,.004))]
 tasks += [('scar',.2,12,u,t,.004,False) for u,t in itertools.product((.25,1.),('off','attraction'))]
 tasks += [('scar',dt,n,.25,t,.004,True) for dt,n,t in itertools.product((.1,),(12,24),('off','attraction'))]
 with ProcessPoolExecutor(max_workers=6) as ex:rows=list(ex.map(run,tasks))
 q=pd.DataFrame(rows);q.to_csv(HERE/'transport_results.csv',index=False);qa=dict(conditions=len(q),transport_conditions=int((q.transport!='off').sum()),transport_steps=int(q.transport_steps.sum()),**{k:float(q[k].max()) for k in ('transport_error','mass_error','spatial_error','resource_error','field_error')},scope='Exploratory v4.2.11-type conservative precursor transport on transverse strips, first cycle only; second cycle same dynamics. No anatomical validation or full spatial physiology.')
 (HERE/'transport_qa.json').write_text(json.dumps(qa,indent=2));print(qa);print(q[['dt','n','supply','transport','repair_rate_second','carrier_feedback','initial2_cv','loss2','mincarrier2','day20_distal','second_debt','second_mass','second_cart']].to_string(index=False))
