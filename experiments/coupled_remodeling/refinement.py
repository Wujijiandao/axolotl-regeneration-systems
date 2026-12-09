"""Additional targeted refinement and frozen-engine stepwise regression."""
from spatial_transport import *
import zipfile

def regression(args):
 kind,dt,u=args;kw=dict(vascular_cost=.1,rate=5.) if kind=='memory' else dict(KW,sensitivity=0.)
 c=type('Audit',(Bridge,CLS[kind]),{});p=replace(BASE,dt=dt,supply=u);a=c(p,**kw,migration='arrival' if kind=='scar' else 'direct',lineage_mode='limited',mode='off',pattern='uniform');b=fac(kind,'arrival' if kind=='scar' else 'direct',mode='limited')(p)
 mx=0.;count=0
 def state(x):
  return np.r_[x.R,x.P,x.A,x.H,np.asarray([l.mass for l in x.L]).ravel(),x.composition.ravel(),np.asarray(x.memory_mass).ravel(),np.asarray([s.width for s in x.shape]),np.asarray([x.signals(i)['SHH'] for i in range(len(x.L))]),np.asarray([x.ledger[k] for k in x.ledger]).ravel()]
 def check():
  nonlocal mx,count
  mx=max(mx,float(np.max(np.abs(state(a)-state(b)))));count+=1
  assert [l.phase for l in a.L]==[l.phase for l in b.L] and [s.stage for s in a.shape]==[s.stage for s in b.shape]
  assert mx==0.
 for x in (a,b):x.injure(0,5,{});x.injure(1,5,{})
 check()
 for _ in range(round(75/dt)):a.step();b.step();check()
 for x in (a,b):x.injure(0,7,{})
 check()
 for _ in range(round(100/dt)):a.step();b.step();check()
 return dict(kind=kind,dt=dt,supply=u,checkpoints=count,max_difference=mx)
if __name__=='__main__':
 cases=[('scar',dt,n,1.,tr,.004,c) for dt,n,tr,c in itertools.product((.1,.05),(24,),('off','attraction'),(True,False))]
 with ProcessPoolExecutor(max_workers=6) as ex:
  r=list(ex.map(run,cases));reg=list(ex.map(regression,[(k,.2,u) for k,u in itertools.product(('scar','memory'),(.25,1.))]))
 q=pd.DataFrame(r);q.to_csv(HERE/'refinement_results.csv',index=False)
 # External historical archive verification is outside this standalone runner.
 n=0;changed=[]
 qa=dict(refinement_conditions=len(q),regressions=reg,historical_archive_audit="not repeated",**{k:float(q[k].max()) for k in ('transport_error','mass_error','spatial_error','resource_error','field_error')})
 (HERE/'refinement_recomputed_qa.json').write_text(json.dumps(qa,indent=2));print(qa);print(q[['dt','n','transport','carrier_feedback','initial2_cv','loss2','mincarrier2','day20_distal','second_mass']].to_string(index=False))
