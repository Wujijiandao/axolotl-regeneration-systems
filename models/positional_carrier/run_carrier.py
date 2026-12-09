from carrier import *
from dataclasses import replace
from functools import partial
import itertools,csv,json
from concurrent.futures import ProcessPoolExecutor
from search import assess
from run_authority import test
P=Path(__file__).resolve().parent
CLS={'memory':CarrierMemory,'scar':CarrierScar}
def fac(kind,migration,carrier='density',mode='compensated'):
    kw=dict(vascular_cost=.1,rate=5.) if kind=='memory' else dict(KW,sensitivity=0.)
    return partial(CLS[kind],**kw,migration=migration,carrier=carrier,lineage_mode=mode)
def simulate(z):
    kind,migration,dt,avail,carrier,rescue=z
    x=fac(kind,migration,carrier)(replace(BASE,dt=dt));x.injure(0,5,{'lineage_ct':avail});x.advance(75)
    l=x.L[0];first=l.completed_at;firstmass=sum(l.mass[5:])/7;firstcoverage=x.composition_readout()['typed_coverage'];assert first is not None
    ctl={'hh_add':1.,'fgf_add':1.} if rescue else {}
    x.injure(0,7,ctl);rd=x.carrier_readout(0);t0=x.t;trace=[]
    for n in range(round(100/dt)+1):
        if n%round(2/dt)==0:
            l=x.L[0];s=x.signals(0);trace.append(dict(t=x.t-t0,restored=sum(l.mass[7:])/5,closure=l.W,recruitment=l.B,SHH=s['SHH'],FGF8=s['FGF8'],HH=s['HH'],effective_FGF=s['FGF8_effective'],**x.carrier_readout(0)))
        if l.phase=="complete":break
        if n<round(100/dt):x.step()
    l=x.L[0];out=dict(kind=kind,migration=migration,dt=dt,availability=avail,carrier=carrier,rescue=rescue,first_completion=first,first_mass=firstmass,first_coverage=firstcoverage,**rd,onset=l.onset,completion=l.completed_at,phase=l.phase,restored=sum(l.mass[7:])/5,peak_SHH=max(r['SHH'] for r in trace),peak_FGF8=max(r['FGF8'] for r in trace),balance=max(map(abs,x.balance())),mass_error=x.max_mass_error)
    for r in trace:r.update(kind=kind,migration=migration,dt=dt,availability=avail,carrier=carrier,rescue=rescue)
    return out,trace

def regression(z):
    kind,migration,dt=z;f=fac(kind,migration,mode='limited');q,_,bal=assess(f,dt=dt)
    y=[test(f,dt=dt,case=k) for k in ('normal','missing','missing_release','vegf','nerve','aa')];extra=[y[0]['stage']=='complete',y[1]['stage']=='blastema',y[2]['mid_stage']=='blastema' and y[2]['stage']=='complete',*[u['stage']=='blastema' for u in y[3:]]]
    q.update(zip(('normal_completion','missing_source_no_bypass','release_without_reinjury','vegf_no_false_transition','nerve_no_false_transition','aa_no_false_transition'),extra))
    return dict(kind=kind,mode=migration,dt=dt,checks={k:bool(v) for k,v in q.items()},balance=float(bal))
def supply(z):
    kind,migration,dt,s,n=z;x=fac(kind,migration,mode='limited')(replace(BASE,dt=dt,supply=s))
    for i in range(n):x.injure(i,5,{})
    x.advance(100);l=x.L[0];return dict(kind=kind,mode=migration,dt=dt,supply=s,n=n,onset=l.onset,completion=l.completed_at)
def pulse(z):
    kind,migration,dt,off=z;x=fac(kind,migration,mode='limited')(replace(BASE,dt=dt));x.injure(0,5,{});x.advance(off);x.L[0].controls['pdgfr']=0.;x.advance(100-off);l=x.L[0];return dict(kind=kind,mode=migration,dt=dt,off=off,onset=l.onset,completion=l.completed_at,phase=l.phase)
def write(name,rows):
    with (P/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    cfg=list(itertools.product(CLS,('direct','arrival'),(.2,.1)))
    tasks=[(*c,a,m,r) for c in cfg for a in (0.,.1,.25,.5,1.) for m,r in (('identity_only',False),('density',False),('density',True))]
    with ProcessPoolExecutor(max_workers=6) as ex:
        rs=list(ex.map(simulate,tasks));write('protocols.csv',[a for a,b in rs]);write('trajectories.csv',[r for a,b in rs for r in b]);print('protocols',len(rs),flush=True)
        result=list(ex.map(regression,cfg));(P/'regressions.json').write_text(json.dumps(result,indent=2));print('regressions done',flush=True)
        write('supply.csv',list(ex.map(supply,[(*c,s,n) for c in cfg for s in (.25,.3,1.) for n in (1,2)])));write('pulse.csv',list(ex.map(pulse,[(*c,t) for c in cfg for t in (1.,3.)])));print('compatibility done',flush=True)
