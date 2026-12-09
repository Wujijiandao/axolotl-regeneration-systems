"""Re-evaluate v4.2.4 supply and delayed-blockade protocols; also inherited CT perturbation."""
from run import *
def supply_task(task):
    kind,migration,dt,supply,n=task;x=factory(kind,migration,'limited')(replace(BASE,dt=dt,supply=supply))
    for i in range(n):x.injure(i,5,{})
    x.advance(100);l=x.L[0]
    return dict(kind=kind,mode=migration,dt=dt,supply=supply,n=n,onset=l.onset,completion=l.completed_at,balance=max(map(abs,x.balance())),mass_error=x.max_mass_error)
def pulse_task(task):
    kind,migration,dt,off=task;x=factory(kind,migration,'limited')(replace(BASE,dt=dt));x.injure(0,5,{});x.advance(off);x.L[0].controls['pdgfr']=0.;x.advance(100-off);l=x.L[0]
    return dict(kind=kind,mode=migration,dt=dt,off=off,onset=l.onset,completion=l.completed_at,phase=l.phase,balance=max(map(abs,x.balance())),mass_error=x.max_mass_error)
def ct_task(task):
    kind,migration,dt,fraction=task;xs=[factory(kind,migration,m)(replace(BASE,dt=dt)) for m in ('prior','limited')];err=0.
    for x in xs:x.injure(0,5,{});x.ablate_ct(0,fraction)
    for n in range(round(100/dt)):
        for x in xs:x.step()
        err=max(err,float(np.max(np.abs(snapshot(xs[0])-snapshot(xs[1])))))
    return dict(kind=kind,mode=migration,dt=dt,ablation=fraction,prior_completion=xs[0].L[0].completed_at,new_completion=xs[1].L[0].completed_at,max_core_error=err)
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=6) as ex:
        write('supply.csv',list(ex.map(supply_task,itertools.product(CL,('direct','arrival'),(.2,.1),(.25,.3,1.),(1,2)))))
        write('pulse.csv',list(ex.map(pulse_task,itertools.product(CL,('direct','arrival'),(.2,.1),(1.,3.)))))
        write('inherited_ct.csv',list(ex.map(ct_task,itertools.product(CL,('direct','arrival'),(.2,.1),(.5,1.)))))
