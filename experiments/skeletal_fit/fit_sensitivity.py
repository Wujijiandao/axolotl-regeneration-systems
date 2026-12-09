"""Fixed-rate ratio sensitivity: no added fitted parameters; same historical folds."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
O=Path(__file__).parent
D=O.parents[1]/'data/external/aires_fig1.csv'
if not D.is_file(): raise SystemExit(f'External attributed input required: {D}. See docs/DATA_SOURCES.md.')
a=pd.read_csv(D);a['region']=a.group.str[:3];a=a.groupby(['readout','dpa','region']).value.mean().reset_index()
xgrid=np.linspace(0,80,16001);rows=[]
for rho in [.5,2.]:
 for model in ['feedback','pulse']:
  s=solve_ivp(lambda x,y:[-y[0]*y[1],rho*((y[0] if model=='feedback' else np.exp(-x))-y[1])],(0,80),[1.,0.],t_eval=xgrid,rtol=1e-10,atol=1e-12,method='DOP853');assert s.success
  f=CubicSpline(xgrid,(1-s.y[0])/(1 if model=='feedback' else -np.expm1(-1)))
  for read,g in a.groupby('readout'):
   t=g.dpa.to_numpy();r=g.region.to_numpy();y=g.value.to_numpy()
   for held in [7,9,11,15,18]:
    use=t!=held
    def pred(p):return 1-np.where(r=='dia',p[2],p[3])*f(np.maximum(t-p[0],0)*p[1])
    opt=min([least_squares(lambda p:(pred(p)-y)[use],[d,k,.4,.06],bounds=([0,.005,0,0],[8,4,.99,.99]),max_nfev=1000) for d in [0,6.5,7.5] for k in [.15,.8,2]],key=lambda a:a.cost)
    rows.append(dict(rho=rho,model=model,readout=read,held=held,rmse=np.sqrt(np.mean((pred(opt.x)-y)[~use]**2)),success=bool(opt.success)))
r=pd.DataFrame(rows);r.to_csv(O/'remodeling_v435_sensitivity.csv',index=False)
print(r.groupby(['rho','readout','model']).rmse.apply(lambda v:np.sqrt(np.mean(v*v))).unstack());print('fits',len(r),'successful',r.success.sum(),'starts',len(r)*9)
