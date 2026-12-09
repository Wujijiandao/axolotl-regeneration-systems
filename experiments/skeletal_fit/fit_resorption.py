"""Equal-complexity reduced resorption comparisons, historical Aires Fig 1 data.
No conversion of normalized lengths into mass. No fit to osteoclast counts or expression.
"""
from pathlib import Path
import numpy as np,pandas as pd,json,hashlib
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline
O=Path(__file__).parent
D=O.parents[1]/'data/external/aires_fig1.csv'
if not D.is_file(): raise SystemExit(f'External attributed input required: {D}. See docs/DATA_SOURCES.md.')
a=pd.read_csv(D);a['region']=a.group.str[:3];means=a.groupby(['readout','dpa','region']).value.mean().reset_index()
# equal rates for source decay, effector turnover and removal hazard, dimensionless time x=k(t-delay).
# feedback d'=-od, o'=d-o; pulse d'=-od, o'=exp(-x)-o. Both have same initial conditions.
# pulse response is normalized by final loss 1-exp(-1); fitted A is asymptotic length-loss, not initial substrate capacity.
# feedback final loss is one. A is a length scale only, not measured mass.
X=np.linspace(0,80,16001)
def shape(tol):
 s=solve_ivp(lambda x,y:[-y[0]*y[1],y[0]-y[1]],(0,80),[1,0],t_eval=X,rtol=tol,atol=tol*.01,method='DOP853');assert s.success
 return CubicSpline(X,1-s.y[0]),s
F,s=shape(1e-11);F2,s2=shape(1e-9)
def base(x):return -np.expm1(-x)-x*np.exp(-x)
def response(m,x):
 if m=='gamma':return base(x)
 if m=='pulse':return -np.expm1(-base(x))/(-np.expm1(-1))
 return F(x)
def pred(m,p,t,r):
 delay,k,ad,ae=p;x=np.maximum(t-delay,0)*k
 return 1-np.where(r=='dia',ad,ae)*response(m,x)
rows=[];preds=[]
for read,g in means.groupby('readout'):
 t=g.dpa.to_numpy();r=g.region.to_numpy();y=g.value.to_numpy()
 for m in ['gamma','pulse','feedback']:
  for held in [-1,7,9,11,15,18]:
   use=t!=held;test=(t==held) if held!=-1 else use
   opts=[least_squares(lambda p:pred(m,p,t[use],r[use])-y[use],[d,k,.4,.06],bounds=([0,.005,0,0],[8,4,.99,.99]),max_nfev=1500,ftol=1e-10,xtol=1e-10,gtol=1e-10) for d in [0,4,6.5,7.5] for k in [.1,.7,2.]]
   opt=min(opts,key=lambda q:q.cost);p=opt.x;yp=pred(m,p,t,r)
   rows.append(dict(readout=read,model=m,held_dpa=held,delay=p[0],rate=p[1],amp_dia=p[2],amp_epi=p[3],rmse=np.sqrt(np.mean((yp[test]-y[test])**2)),success=opt.success,starts=len(opts),cost_spread=max(q.cost for q in opts)-opt.cost))
   for ti,ri,yi,pi in zip(t[test],r[test],y[test],yp[test]):preds.append(dict(readout=read,model=m,held_dpa=held,dpa=ti,region=ri,observed=yi,predicted=pi))
r=pd.DataFrame(rows);r.to_csv(O/'remodeling_v435_fits.csv',index=False);pd.DataFrame(preds).to_csv(O/'remodeling_v435_predictions.csv',index=False)
summary=r[r.held_dpa!=-1].groupby(['readout','model']).rmse.apply(lambda x:np.sqrt(np.mean(x*x))).unstack()
print(summary);print(r[r.held_dpa==-1].to_string(index=False));print('held folds',r[r.held_dpa!=-1].pivot(index=['readout','held_dpa'],columns='model',values='rmse'))
qa={'records':len(a),'means':len(means),'fit_conditions':len(r),'optimizations':int(r.starts.sum()),'all_best_success':bool(r.success.all()),'max_dimensionless_shape_tolerance_diff':float(np.max(abs(s.y-s2.y))),'source_sha256':hashlib.sha256(D.read_bytes()).hexdigest(),'scope':'Historical condition means; two readouts and two bones are not independent cohorts. Equal-complexity reduced models; no molecular fit, no biological identification. Four free parameters each, same bounds; delay may hit bounds.'}
(O/'remodeling_v435_qa.json').write_text(json.dumps(qa,indent=2));print(qa)
