import csv,json,itertools
from dataclasses import replace
from functools import partial
from concurrent.futures import ProcessPoolExecutor
from migration import *
from search import assess
from run_authority import test
CL={'memory':(PermissiveMemory,MigrationMemory),'scar':(BridgeScar,MigrationScar)}
def factory(kind,mode):
    cls=CL[kind][0 if mode=='baseline' else 1];kw=dict(vascular_cost=.1,rate=5.) if kind=='memory' else dict(KW,sensitivity=0.)
    if mode!='baseline':kw.update(migration=mode)
    return partial(cls,**kw)
def regression(task):
    kind,mode,dt=task;fac=factory(kind,mode);q,read,bal=assess(fac,dt=dt)
    y=[test(fac,dt=dt,case=k) for k in ('normal','missing','missing_release','vegf','nerve','aa')]
    extra=[y[0]['stage']=='complete',y[1]['stage']=='blastema',y[2]['mid_stage']=='blastema' and y[2]['stage']=='complete',*[u['stage']=='blastema' for u in y[3:]]]
    q.update(zip(('normal_completion','missing_source_no_bypass','release_without_reinjury','vegf_no_false_transition','nerve_no_false_transition','aa_no_false_transition'),extra))
    return dict(kind=kind,mode=mode,dt=dt,passed=sum(q.values()),total=len(q),checks=q,readout=read,balance=bal)
def protocol(task):
    kind,mode,dt,case=task;x=factory(kind,mode)(replace(BASE,dt=dt));x.injure(0,5,{'pdgfr':0. if case!='normal' else 1.});l=x.L[0];records=[]
    for n in range(round(100/dt)+1):
        if case=='release' and n==round(3/dt):l.controls['pdgfr']=1.
        if n%round(1/dt)==0:records.append(dict(kind=kind,mode=mode,dt=dt,case=case,t=n*dt,W=l.W,B=l.B,arrival=getattr(x,'arrival',[None])[0],restored=sum(l.mass[5:])/7,phase=l.phase))
        if n<round(100/dt):x.step()
    return dict(kind=kind,mode=mode,dt=dt,case=case,onset=l.onset,completion=l.completed_at,closure=l.W,restored=sum(l.mass[5:])/7,phase=l.phase,balance=max(map(abs,x.balance()))),records
if __name__=='__main__':
    tasks=list(itertools.product(CL,('baseline','direct','arrival'),(.2,.1)))
    with ProcessPoolExecutor(max_workers=4) as ex:
        result=list(ex.map(protocol,itertools.product(CL,('baseline','direct','arrival'),(.2,.1),('normal','block','release'))))
        for name,data in [('protocols.csv',[r for r,_ in result]),('trajectories.csv',[v for _,r in result for v in r])]:
            with (P/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
        rows=[]
        for row in ex.map(regression,tasks):
            rows.append(row);(P/'regressions.json').write_text(json.dumps(rows,indent=2));print(row['kind'],row['mode'],row['dt'],row['passed'],flush=True)
