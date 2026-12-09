"""Independent minimal reconstruction of composition-feedback hypothesis, not historical v4.3.3 code.
No animal calibration. Frozen model untouched. Run with Python, numpy, scipy.
"""
import numpy as np, csv, json, itertools
from scipy.integrate import solve_ivp
from pathlib import Path
OUT=Path(__file__).parent

def run(mode,tau,supply,sign,rtol):
    target=np.array([.5,.5]); m0=target+sign*np.array([-.15,.15]); R0=.4
    # mature tissues, immature precursors, perceived occupancy, resource, cumulative gross, removal, source, resource decay
    initial=np.r_[m0,[0.,0.],m0,R0,0.,0.,0.,0.]
    def rhs(t,y):
        m=y[:2];p=y[2:4];s=y[4:6];R=max(y[6],0);occ=m+p
        gap=max(0.,1-occ.sum()); d=np.maximum(target-s,0.)
        if mode=='fixed': w=target
        else: w=d/d.sum() if d.sum()>1e-12 else target
        # continuous production limited by available vacancy and resources
        gross=1.2*gap*R/(.15+R); g=gross*w
        excess=np.maximum(s-target,0.)
        if mode in ('fixed','deficit_only'): excess*=0
        elif mode=='one_way': excess[0 if sign==1 else 1]=0
        # proportional-to-available-tissue removal; cannot remove absent material
        removal=.5*excess*np.maximum(m,0.)/(.05+np.maximum(m,0.))
        maturation=.25*p
        loss=.08*R
        return np.r_[maturation-removal,g-maturation,(occ-s)/tau,supply-gross-loss,gross,removal.sum(),supply,loss]
    ts=np.linspace(0,160,801)
    sol=solve_ivp(rhs,(0,160),initial,t_eval=ts,rtol=rtol,atol=rtol*.01,method='LSODA')
    assert sol.success,sol.message
    z=sol.y; occ=z[:2]+z[2:4];mass=occ.sum(axis=0); e=np.abs(occ-target[:,None]).sum(axis=0);cov=1-np.maximum(target[:,None]-occ,0).sum(axis=0)
    masserr=np.max(np.abs(mass-1-z[7]+z[8]));reserr=np.max(np.abs(z[6]-R0-z[9]+z[7]+z[10]));
    assert masserr<1e-7 and reserr<1e-7 and np.min(z[:4])>-1e-6 and np.max(mass)<1.000001
    return dict(mode=mode,tau=tau,supply=supply,initial_sign=sign,coverage=cov[-1],composition_l1=e[-1],mass=mass[-1],gross=z[7,-1],removed=z[8,-1],max_mass_error=masserr,max_resource_error=reserr,overshoot=float(np.max(np.maximum(sign*(occ[0]-.5),0))))
if __name__=='__main__':
    rows=[]; maxdiff=0
    for args in itertools.product(['fixed','deficit_only','one_way','two_way'],[.25,4.,16.],[.02,.12],[-1,1]):
        a=run(*args,1e-7);b=run(*args,1e-9);rows.append(b)
        maxdiff=max(maxdiff,*[abs(a[k]-b[k]) for k in ['coverage','gross','mass','composition_l1']])
    with (OUT/'results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    qa={'conditions':len(rows),'solves':len(rows)*2,'max_mass_error':max(x['max_mass_error'] for x in rows),'max_resource_error':max(x['max_resource_error'] for x in rows),'max_endpoint_tolerance_difference':maxdiff,'scope':'New independent reduced model, not exact reconstruction of v4.3.3. No biological calibration.'}
    (OUT/'qa.json').write_text(json.dumps(qa,indent=2));print(qa)
    for r in rows:
        if r['supply']==.02 and r['initial_sign']==1:print(r['mode'],r['tau'],*(round(r[k],6) for k in ('coverage','gross','mass','overshoot')))
