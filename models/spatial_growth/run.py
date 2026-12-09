"""Growing transverse strip, conservative material coordinate, uniform CT input."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.fft import dct,idct
from concurrent.futures import ProcessPoolExecutor
P=Path(__file__).resolve().parent
TRACE=P.parents[1]/'data/model_inputs/paid_ct_traces.csv'
D=.0004; ell=.075; ps=.25; K=.25; kc=.125; eps=1e-9; nm=16

def run(args):
 kind,sched,chi,n,dt=args; a=pd.read_csv(TRACE); a=a[(a.kind==kind)&(a.dt==.1)]
 t=np.arange(round(80/dt)+1)*dt; M=np.interp(t,a.t,a.ct); W=np.full_like(M,1.4) if sched=='fixed' else .6+.8*np.clip(M/.5,0,1)**{'early':.4,'linear':1.,'late':3.}[sched]
 y=(np.arange(n)+.5)/n; ms=np.arange(1,nm+1); basis=np.cos(np.pi*ms[:,None]*y); eig=4*n*n*np.sin(np.pi*np.arange(n)/(2*n))**2
 m=np.zeros(n); c=m.copy(); pb=cb=0.; x=np.zeros(nm); z=x.copy(); peak=x.copy(); x0=0.; maxmass=0.; minm=0.; rows=[]; k0=round(10/dt)
 def rhs(m,w,S):
  v=idct(dct((m/w)/(1+m/w/ps),norm='ortho')/(1+ell**2*eig/w**2),norm='ortho'); vel=chi*np.diff(v)*n/w**2
  flux=-D*n/w**2*np.diff(m)+np.maximum(vel,0)*m[:-1]+np.minimum(vel,0)*m[1:]; div=np.zeros(n);div[:-1]-=n*flux;div[1:]+=n*flux
  return div+S-K*m
 for i,tt in enumerate(t):
  if i==k0: x0=eps*pb; m+=x0*basis.sum(axis=0);x[:]=x0
  maxmass=max(maxmass,abs(m.mean()+2*c.mean()-M[i]));minm=min(minm,float(m.min()))
  if i%round(1/dt)==0:
   A=chi*(pb/W[i])/(1+pb/W[i]/ps)**2; q=eig[1:nm+1]/W[i]**2; rate=q*(A/(1+ell**2*q)-D)-K
   rows.append(dict(kind=kind,schedule=sched,chi=chi,n=n,dt=dt,t=tt,width=W[i],paid=M[i],precursor=pb,cartilage=cb,instant_mode=int(np.argmax(rate)+1),instant_rate=rate.max(),**{f'lin_{j}':z[j-1] for j in ms}))
  if i==len(t)-1:break
  S=(M[i+1]-M[i])/dt; w=(W[i]+W[i+1])/2; pm=pb*np.exp(-K*dt/2)+S*(-np.expm1(-K*dt/2))/K; pn=pb*np.exp(-K*dt)+S*(-np.expm1(-K*dt))/K; cb+=(M[i+1]-M[i]-pn+pb)*kc/K
  mid=m+dt*rhs(m,w,S)/2; c+=dt*kc*mid; m+=dt*rhs(mid,w,S)
  if i>=k0:
   A=chi*(pm/w)/(1+pm/w/ps)**2; q=eig[1:nm+1]/w**2; rate=q*(A/(1+ell**2*q)-D)-K; gain=np.exp(rate*dt); integ=np.full(nm,dt); mask=np.abs(rate)>1e-12;integ[mask]=np.expm1(rate[mask]*dt)/rate[mask];z+=kc*x*integ;x*=gain;peak=np.maximum(peak,abs(x)/x0)
  pb=pn
 actual=2*basis@c/n; j=int(np.argmax(abs(z))); jnum=int(np.argmax(abs(actual)))
 end=dict(kind=kind,schedule=sched,chi=chi,n=n,dt=dt,seed_amplitude=x0,linear_mode=j+1,numeric_mode=jnum+1,peak_precursor_mode=int(np.argmax(peak)+1),terminal_precursor_mode=int(np.argmax(abs(x))+1),max_cartilage_gain=float(z[j]/x0),numeric_cartilage_gain=float(actual[j]/x0),relative_spectrum_error=float(np.linalg.norm(actual-z)/max(np.linalg.norm(z),1e-30)),max_mass_error=maxmass,min_precursor=minm,final_cartilage=c.mean(),max_peak_gain=peak.max())
 spec=[dict(kind=kind,schedule=sched,chi=chi,n=n,dt=dt,mode=j+1,cartilage_gain=z[j]/x0,numeric_gain=actual[j]/x0,precursor_peak_gain=peak[j],terminal_log_gain=np.log(max(x[j]/x0,1e-300))) for j in range(nm)]
 return rows,end,spec
if __name__=='__main__':
 cfg=[(k,s,c,41,.02) for k in ('scar','memory') for s in ('fixed','early','linear','late') for c in (.08,.12,.15)] + [('scar',s,.12,n,d) for s in ('early','late') for n,d in ((41,.01),(81,.01),(81,.005))]
 with ProcessPoolExecutor(max_workers=6) as ex: r=list(ex.map(run,cfg))
 for name,rows in [('history',[a for x,_,_ in r for a in x]),('endpoints',[e for _,e,_ in r]),('spectra',[a for _,_,x in r for a in x])]:pd.DataFrame(rows).to_csv(P/(name+'.csv'),index=False)
 print(pd.DataFrame([e for _,e,_ in r]).to_string(index=False))
