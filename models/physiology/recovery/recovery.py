"""v3.1 candidate: decaying exposure driven by paid tissue production, not a measured depletion state.
Run from this directory with Python 3.10+, numpy/scipy. Uses frozen v3.0 archive sibling.
"""
import sys,math,csv,json,itertools
from pathlib import Path
from dataclasses import replace
from statistics import NormalDist
import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr
P=Path(__file__).resolve().parent; OLD=P.parent/'system_v32';sys.path.insert(0,str(OLD))
if not OLD.exists():
 OLD=P.parent/"base";sys.path.insert(0,str(OLD))
from fatigue import Fatigue,BASE
O=P/'results';O.mkdir(exist_ok=True)
class Recovery(Fatigue):
 def __init__(self,*args,half=math.inf,**kw):
  super().__init__(*args,**kw);self.half=half;self.exposure=0.
 def step(self):
  old=self.ledger['growth'][0];super().step(); inc=(self.ledger['growth'][0]-old)/14
  self.exposure=self.exposure*math.exp(-math.log(2)*self.p.dt/self.half)+inc
 def features(self,i):
  d,u,z=super().features(i);return d,self.exposure,z

def save(n,rows):
 with (O/n).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
if __name__ == "__main__":
 H={(float(r['interval']),r['mode'],int(r['cycle'])):{k:float(r[k]) for k in ('D_excess','load','critical_attenuation')} for r in csv.DictReader((OLD/'results/history_capacity.csv').open())}
 obs=list(csv.DictReader((OLD/'data/bryant_aggregate.csv').open()))
 for r in obs:r['cycle']=int(r['cycle']);r['rate']=float(r['rate'])
 halves=[35.,70.,140.,280.,560.,math.inf];ref={};history=[]
 # Exact recurrence on the paid-growth stream; use healthy (zero history effect) histories for calibration.
 for t,mode,h in itertools.product((70.,100.),('fixed','distal'),halves):
  c=Recovery(BASE,half=h)
  for n in range(1,6):
   cut=5 if mode=='fixed' else 2+n
   for i in (0,1):c.injure(i,cut)
   d,u,z=c.features(0);k=(t,mode,n);ref[t,mode,n,h]=u
   assert abs(d-H[k]['D_excess'])<1e-8
   if math.isinf(h):assert abs(u-H[k]['load'])<1e-8
   history.append(dict(interval=t,mode=mode,cycle=n,half=str(h),D=d,U=u));c.advance(t);assert all(c.L[i].phase=='complete' for i in (0,1))
 save('reference_exposures.csv',history)
 def pred(rows,p,t,h):
  a,b,sig,ratio=p;out=[]
  for r in rows:
   rs=[]
   for j in range(1,r['cycle']+1):
    z=H[t,r['mode'],j];rs.append((a*z['D_excess']+b*ref[t,r['mode'],j,h])/z['critical_attenuation'])
   risk=max(rs) if r['readout']=='no_outgrowth' else max(max(rs),rs[-1]/ratio)
   s=1 if risk<=1e-14 else float(ndtr(-math.log(risk)/sig));out.append(1-s if r['readout']=='no_outgrowth' else s)
  return np.array(out)
 def fit(rows,t,h):
  y=[r['rate'] for r in rows];best=None
  for start in ([.4,.13,.5,.75],[.8,.5,.3,.8]):
   x=least_squares(lambda p:pred(rows,p,t,h)-y,start,bounds=([0,0,.05,.08],[10,20,3,1]),max_nfev=500).x;err=np.mean((pred(rows,x,t,h)-y)**2)
   if best is None or err<best[0]:best=err,x
  return best[1]
 fits=[];par={}
 for t,h in itertools.product((70.,100.),halves):
  p=fit(obs,t,h);par[t,h]=p;cv=[]
  for j in range(1,6):
   tr=[r for r in obs if r['cycle']!=j];te=[r for r in obs if r['cycle']==j];pp=fit(tr,t,h);cv.extend((pred(te,pp,t,h)-[r['rate'] for r in te])**2)
  fits.append(dict(interval=t,half=str(h),a=p[0],b=p[1],sigma=p[2],ratio=p[3],rmse=float(np.sqrt(np.mean((pred(obs,p,t,h)-[r['rate'] for r in obs])**2))),loco=float(np.sqrt(np.mean(cv))),transfer=float(np.sqrt(np.mean((pred(obs,p,170-t,h)-[r['rate'] for r in obs])**2)))))
 save('recovery_fit.csv',fits);print('fits',fits,flush=True)
 # Deliberately compare predictions under a common calibrated parameter set per recovery law,
 # not re-fit to changed scheduling. 9 quantile points, 3 schedules, 2 gaps, 3 laws.
 rows=[]
 for h,mode,t in itertools.product((70.,280.,math.inf),('fixed','distal','rotate'),(70.,140.)):
  a,b,sigma,_=par[70.,h]
  for j in range(9):
   s=math.exp(sigma*NormalDist().inv_cdf((j+.5)/9));c=Recovery(BASE,half=h,a=a,b=b,sensitivity=s)
   for n in range(1,6):
    cut=2+n if mode=='distal' else 5;inds=(0,1) if mode!='rotate' or n%2 else (2,3)
    for i in inds:c.injure(i,cut)
    q=c.records[-2];c.advance(t);l=c.L[inds[0]]
    rows.append(dict(half=str(h),mode=mode,interval=t,quantile=j,sensitivity=s,cycle=n,quality=q['quality'],load=q['paid_load'],local=q['D_excess'],phase=l.phase,restored=c.row(inds[0])['restored'],balance=max(map(abs,c.balance()))))
    if any(c.L[i].phase!='complete' for i in inds):break
 save('recovery_sequences.csv',rows)
 summ=[]
 for h,mode,t in itertools.product((70.,280.,math.inf),('fixed','distal','rotate'),(70.,140.)):
  last={r['quantile']:r for r in rows if r['half']==str(h) and r['mode']==mode and r['interval']==t}
  summ.append(dict(half=str(h),mode=mode,interval=t,blocked=sum(r['phase']=='blocked' for r in last.values()),complete5=sum(r['cycle']==5 and r['phase']=='complete' for r in last.values()),incomplete=sum(r['phase'] not in ('complete','blocked') for r in last.values()),n=len(last)))
 save('recovery_summary.csv',summ);print('summary',summ,flush=True)
 # Test the existing failure latch, keeping all parameters fixed, without introducing an artificial rescue.
 a,b,sig,_=par[70.,math.inf];latch=[]
 for use_latch,dt,s in itertools.product((True,False),(.2,.1),(1.5,2.0)):
  c=Recovery(replace(BASE,latch=use_latch,dt=dt),a=a,b=b,sensitivity=s)
  for n in range(1,6):
   for i in (0,1):c.injure(i,5)
   c.advance(70);l=c.L[0];before=l.phase
   if any(c.L[i].phase!='complete' for i in (0,1)):
    c.advance(140);latch.append(dict(latch=use_latch,dt=dt,s=s,cycle=n,before=before,after=c.L[0].phase,restored=c.row()['restored'],B=c.L[0].B,closure=c.L[0].W,balance=max(map(abs,c.balance()))));break
  else:latch.append(dict(latch=use_latch,dt=dt,s=s,cycle=5,before='complete',after='complete',restored=1,B=c.L[0].B,closure=c.L[0].W,balance=max(map(abs,c.balance()))))
 save('latch_ablation.csv',latch);print('latch',latch,flush=True)
 (O/'qa.json').write_text(json.dumps(dict(reference_histories=24,fit_profiles=len(fits),sequence_count=162,sequence_rows=len(rows),latch_protocols=len(latch),max_balance=max(r['balance'] for r in rows+latch)),indent=2))
