"""Exploratory aggregate fate-to-resource bridge, outside frozen manuscript authority."""
from pathlib import Path
import sys,json,itertools,csv
import numpy as np
from concurrent.futures import ProcessPoolExecutor
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'models/positional_carrier'))
from run_carrier import CLS, BASE, KW, replace

def fate(b):
    assert b>=0
    a=min(1.,2*b/(1+b)); kc=.125*2*b/(1+b); ks=.125; ka=.4*max(0.,b-1)**2
    K=kc+ks+ka
    return a*(kc+ks)/K,1-a,a*ka/K

class YieldBridge:
    def __init__(self,*args,bmp=None,enabled=True,pay_loss=True,**kwargs):
        self.bmp=bmp or {}; self.enabled=enabled; self.pay_loss=pay_loss; self.requests=[]
        self.gross=0.;self.net=0.;self.unincorporated=0.;self.apoptotic=0.;self.max_step_mass_error=0.
        super().__init__(*args,**kwargs)
        assert self.lineage_mode=='limited'
    def availability(self,l):
        w=super().availability(l)
        if self.enabled:
            i=next(i for i,x in enumerate(self.L) if x is l)
            w[0]*=fate(self.bmp.get(i,1.))[0]
        return w
    def growth_request(self,l,v):
        q=super().growth_request(l,v)
        i=next(i for i,x in enumerate(self.L) if x is l)
        raw=super().availability(l); effective=self.availability(l)
        gross=q*raw.sum()/effective.sum() if effective.sum()>0 else 0.
        if not self.enabled or fate(self.bmp.get(i,1.))[0]==1.: gross=q
        _,u,a=fate(self.bmp.get(i,1.)) if self.enabled else (1.,0.,0.)
        ct=gross*raw[0]/raw.sum() if raw.sum()>0 else 0.
        self.requests.append((q,gross,ct*u,ct*a) if self.pay_loss else (q,q,0.,0.))
        return q
    def take(self,req,kind):
        if kind!='growth':return super().take(req,kind)
        q,g,u,a=np.sum(self.requests,axis=0) if self.requests else (0.,0.,0.,0.)
        assert abs(q-req[0])<1e-10 and abs(g-q-u-a)<1e-10
        f=super().take([g,.65*g],kind)
        self.gross+=g*f;self.net+=q*f;self.unincorporated+=u*f;self.apoptotic+=a*f
        return f
    def step(self):
        self.requests=[]; old=sum(sum(l.mass) for l in self.L); before=self.net
        super().step()
        self.max_step_mass_error=max(self.max_step_mass_error,abs(sum(sum(l.mass) for l in self.L)-old-(self.net-before)))
        assert self.max_step_mass_error<1e-8

def run(args):
    kind,dt,supply,n,bmp,mode=args
    cls=CLS[kind] if mode=='original' else type('LiveYield',(YieldBridge,CLS[kind]),{})
    kw=dict(vascular_cost=.1,rate=5.) if kind=='memory' else dict(KW,sensitivity=0.)
    if mode!='original':kw.update(bmp={0:bmp},enabled=(mode in ('on','unpaid')),pay_loss=(mode!='unpaid'))
    x=cls(replace(BASE,dt=dt,supply=supply),**kw,migration='arrival' if kind=='scar' else 'direct',carrier='density',lineage_mode='limited')
    for i in range(n):x.injure(i,5,{})
    rows=[]; minR=list(x.R)
    for j in range(round(100/dt)+1):
        if j%round(1/dt)==0:rows.append([x.t,*x.R,x.P,x.A,x.H,*[v for l in x.L for v in l.mass],*x.composition.ravel()])
        if j<round(100/dt):x.step();minR=[min(a,b) for a,b in zip(minR,x.R)]
    l=x.L[0];m=x.L[1];err=max(map(abs,x.balance())); assert err<1e-8
    if mode=='original':return {},np.array(rows)
    residual=abs(x.gross-x.net-x.unincorporated-x.apoptotic)
    assert residual<1e-8 and abs(x.gross-x.ledger['growth'][0])<1e-8
    return dict(kind=kind,dt=dt,supply=supply,injuries=n,bmp=bmp,mode=mode,completion=l.completed_at,other_completion=m.completed_at,restored=sum(l.mass[5:])/7,other_restored=sum(m.mass[5:])/7,gross=x.gross,net=x.net,unincorporated=x.unincorporated,apoptotic=x.apoptotic,min_Raa=minR[0],min_Rlip=minR[1],resource_error=err,fate_error=residual,step_mass_error=x.max_step_mass_error),np.array(rows)

if __name__=='__main__':
    base=list(itertools.product(('scar','memory'),(.2,.1),(1.,.25),(2,)))
    tasks=[(*a,b,'on') for a in base for b in (.1,1.,3.)]+[(*a,b,'unpaid') for a in base for b in (.1,3.)]
    original=[(*a,1.,'original') for a in base]
    sent=[('scar',.1,.25,2,3.,'off'),('memory',.1,.25,2,3.,'off')]
    with ProcessPoolExecutor(max_workers=6) as ex: results=list(ex.map(run,original+tasks+sent))
    ref={a:r for a,(_,r) in zip(base,results[:len(base)])}
    result=results[len(base):len(base)+len(tasks)]
    diffs=[float(np.max(np.abs(v-ref[t[:4]]))) for t,(r,v) in zip(tasks,result) if t[4]==1.]
    assert max(diffs)==0.,max(diffs)
    for t,(r,v) in zip(sent,results[-len(sent):]):assert np.array_equal(v,ref[t[:4]])
    rows=[r for r,_ in result]
    with (HERE/'endpoints.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    qa=dict(candidate_conditions=sum(r['mode']=='on' for r in rows),rate_only_comparators=sum(r['mode']=='unpaid' for r in rows),original_trajectory_checks=len(diffs),disabled_sentinels=len(sent),max_reference_difference=max(diffs),max_resource_error=max(r['resource_error'] for r in rows),max_fate_error=max(r['fate_error'] for r in rows),max_step_mass_error=max(r['step_mass_error'] for r in rows),scope='Quasi-steady fate-yield feedback only; no spatial or biological validation.')
    (HERE/'qa.json').write_text(json.dumps(qa,indent=2));print(json.dumps(qa,indent=2))
