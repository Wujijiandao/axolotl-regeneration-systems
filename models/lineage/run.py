import csv,json,itertools
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import partial
from lineage import *
from search import assess
from run_authority import test
CL={'memory':(MigrationMemory,LineageMemory),'scar':(MigrationScar,LineageScar)}
def factory(kind,migration,mode):
    kw=dict(vascular_cost=.1,rate=5.) if kind=='memory' else dict(KW,sensitivity=0.)
    kw.update(migration=migration)
    if mode!='prior':kw.update(lineage_mode=mode)
    return partial(CL[kind][0 if mode=='prior' else 1],**kw)
def snapshot(x):
    return np.array([x.t,*x.R,x.P,x.A,x.H,*[v for l in x.L for v in [*l.mass,l.W,l.B,l.pattern,l.age,l.S,l.wound_response]]])
def protocol(task):
    kind,migration,dt,case=task;modes=('prior','limited','compensated','pooled')
    xs={m:factory(kind,migration,m)(replace(BASE,dt=dt)) for m in modes}
    c={'pdgfr':0.} if case in ('block','release') else {'lineage_muscle':0.} if case=='muscle_loss' else {'lineage_ct':0.} if case=='ct_loss' else {}
    for x in xs.values():x.injure(0,5,c.copy())
    records=[];err={m:0. for m in modes};recut_error={m:0. for m in modes}
    for n in range(round(140/dt)+1):
        if case=='release' and n==round(3/dt):
            for x in xs.values():x.L[0].controls['pdgfr']=1.
        if case=='recut' and n==round(75/dt):
            for m,x in xs.items():
                if m!='prior':before=x.composition[0,:7].copy()
                x.injure(0,7,{})
                if m!='prior':recut_error[m]=float(np.max(np.abs(before-x.composition[0,:7])));assert recut_error[m]==0 and not x.composition[0,7:].any()
        for m,x in xs.items():
            err[m]=max(err[m],float(np.max(np.abs(snapshot(x)-snapshot(xs['prior'])))))
            if n%round(2/dt)==0:
                l=x.L[0];r=dict(kind=kind,migration=migration,dt=dt,case=case,mode=m,t=n*dt,closure=l.W,recruitment=l.B,restored=sum(l.mass[l.cut:])/(12-l.cut),phase=l.phase)
                if m!='prior':r.update(x.composition_readout());r['forbidden_mass']=x.max_forbidden
                records.append(r)
        if n<round(140/dt):
            for x in xs.values():x.step()
    result=[]
    for m,x in xs.items():
        l=x.L[0];r=dict(kind=kind,migration=migration,dt=dt,case=case,mode=m,onset=l.onset,completion=l.completed_at,phase=l.phase,restored=sum(l.mass[l.cut:])/(12-l.cut),max_core_error=err[m],balance=max(map(abs,x.balance())),recut_error=recut_error[m])
        if m!='prior':r.update(x.composition_readout(),mass_error=x.max_mass_error,forbidden_mass=x.max_forbidden)
        result.append(r)
    return result,records

def regression(task):
    kind,migration,dt=task;fac=factory(kind,migration,'limited');q,read,bal=assess(fac,dt=dt)
    y=[test(fac,dt=dt,case=k) for k in ('normal','missing','missing_release','vegf','nerve','aa')]
    extra=[y[0]['stage']=='complete',y[1]['stage']=='blastema',y[2]['mid_stage']=='blastema' and y[2]['stage']=='complete',*[u['stage']=='blastema' for u in y[3:]]]
    q.update(zip(('normal_completion','missing_source_no_bypass','release_without_reinjury','vegf_no_false_transition','nerve_no_false_transition','aa_no_false_transition'),extra))
    return dict(kind=kind,mode=migration,dt=dt,passed=int(sum(q.values())),total=len(q),checks={k:bool(v) for k,v in q.items()},balance=float(bal))
def write(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (P/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
if __name__=='__main__':
    configs=list(itertools.product(CL,('direct','arrival'),(.2,.1)))
    with ProcessPoolExecutor(max_workers=6) as ex:
        rs=list(ex.map(protocol,[(*c,case) for c in configs for case in ('normal','block','release','muscle_loss','ct_loss','recut')]))
        write('protocols.csv',[r for a,b in rs for r in a]);write('trajectories.csv',[r for a,b in rs for r in b]);print('protocols done',flush=True)
        out=[]
        for r in ex.map(regression,configs):
            out.append(r);(P/'regressions.json').write_text(json.dumps(out,indent=2));print(r['kind'],r['mode'],r['dt'],r['passed'],flush=True)
