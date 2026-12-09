from pathlib import Path
import zipfile,tempfile,sys,shutil,os,json,csv
import numpy as np
import pandas as pd
# Usage: python run.py <frozen-S3.zip> <v4.3.0-run.py or previous-FULL.zip> <output-dir>
root_dir=Path(__file__).resolve().parents[2]
if len(sys.argv)==1:
 s3=root_dir;orig=root_dir/'experiments/gross_net_fate/run.py';out=root_dir/'outputs/temporal_fate'
elif len(sys.argv)==4:
 s3=Path(sys.argv[1]).resolve();orig=Path(sys.argv[2]).resolve();out=Path(sys.argv[3]).resolve()
else: raise SystemExit('Usage: python run.py [<reorganized software root> <gross-net run.py> <output-dir>]')
out.mkdir(parents=True,exist_ok=True)
with tempfile.TemporaryDirectory() as t:
 p=Path(t)
 if s3.is_dir():shutil.copytree(s3,p/'axolotl-regeneration-systems',ignore=shutil.ignore_patterns('.git','.venv','__pycache__','outputs'))
 else:
  with zipfile.ZipFile(s3) as z:z.extractall(p)
 root=p/'axolotl-regeneration-systems';d=root/'experiments/gross_net_fate';d.mkdir(parents=True,exist_ok=True)
 if orig.suffix=='.py':(d/'bridge430.py').write_bytes(orig.read_bytes())
 else:
  with zipfile.ZipFile(orig) as z:(d/'bridge430.py').write_bytes(z.read('experiments/gross_net_fate/run.py'))
 sys.path.insert(0,str(d));from bridge430 import YieldBridge,CLS,BASE,KW,replace,fate
 def rates(b):return min(1.,2*b/(1+b)),.125*2*b/(1+b),.125,.4*max(0.,b-1)**2
 def model(kind,dt,supply,schedule,start,duration):
  cls=type('TemporalYield',(YieldBridge,CLS[kind]),{})
  kw=dict(vascular_cost=.1,rate=5.) if kind=='memory' else dict(KW,sensitivity=0.)
  x=cls(replace(BASE,dt=dt,supply=supply),**kw,migration='arrival' if kind=='scar' else 'direct',carrier='density',lineage_mode='limited',bmp={0:1.})
  x.injure(0,5,{});x.injure(1,5,{})
  # diagnostic cohort on actual paid CT: dynamic competing fates, not applied back to the engine
  P=C=S=L=U=G=QS=0.;maxerr=0.;rows=[];pulse_paid=0.
  for i in range(round(100/dt)):
   b=3. if schedule!='reference' and start<=x.t+dt/2<start+duration else 1.
   x.bmp[0]=b
   # record gross CT request for limb 0, which grows first in engine order.
   # capture via growth_request wrapper; during super step, requests are in growth order.
   prevG=x.gross; prevN=x.net; prevU=x.unincorporated; prevL=x.apoptotic
   original=x.growth_request; requests=[]
   def capture(l,v):
    q=original(l,v); raw=super(YieldBridge,x).availability(l);gross=x.requests[-1][1];ct=gross*raw[0]/raw.sum() if raw.sum()>0 else 0.
    requests.append((l,ct,gross));return q
   x.growth_request=capture
   try:x.step()
   finally:x.growth_request=original
   total=sum(r[2] for r in requests);f=(x.gross-prevG)/total if total>0 else 0.
   g=sum(r[1]*f for r in requests if r[0] is x.L[0]);a,kc,ks,ka=rates(b);K=kc+ks+ka
   # exact competing exits over interval with uniform inflow: P'=a*g/dt-K*P
   admitted=a*g;decay=np.exp(-K*dt);Pnew=P*decay+(admitted/dt)*(-np.expm1(-K*dt))/K
   exits=P+admitted-Pnew;P=Pnew;C+=exits*kc/K;S+=exits*ks/K;L+=exits*ka/K;U+=(1-a)*g;G+=g;QS+=g*fate(b)[0]
   maxerr=max(maxerr,abs(G-P-C-S-L-U));assert maxerr<1e-9
   if b==3.:pulse_paid+=g
   if i%round(1/dt)==0:rows.append(dict(t=x.t,bmp=b,gross_ct=G,precursor=P,cartilage=C,soft_ct=S,apoptosis=L,unincorporated=U,instant_qs_retained=QS,retained_dynamic=P+C+S,restored=sum(x.L[0].mass[5:])/7,other_restored=sum(x.L[1].mass[5:])/7))
  # Follow residual precursor to completion under reference BMP (no loss) to compare final yield, independent of remaining residence time.
  final_retained=P+C+S;assert abs(G-final_retained-L-U)<1e-9
  return dict(kind=kind,dt=dt,supply=supply,schedule=schedule,start=start,duration=duration,restored=sum(x.L[0].mass[5:])/7,other_restored=sum(x.L[1].mass[5:])/7,completion=x.L[0].completed_at,other_completion=x.L[1].completed_at,gross_all=x.gross,gross_ct=G,pulse_ct=pulse_paid,qs_retained=QS,dynamic_retained=final_retained,dynamic_minus_qs=final_retained-QS,apoptotic_dynamic=L,precursor=P,ledger_error=maxerr,resource_error=max(map(abs,x.balance()))),rows
 # Define pulse timing from first baseline half-CT time, independently per branch and supply, fixed across dt.
 endpoints=[]; traces=[]; windows={}
 for kind in ('scar','memory'):
  for supply in (.25,1.):
   r,h=model(kind,.1,supply,'reference',0.,0.);total=r['gross_ct']; first=next(v['t'] for v in h if v['gross_ct']>=.1*total); late=next(v['t'] for v in h if v['gross_ct']>=.6*total);windows[(kind,supply)]=(round(first),round(late));
   for dt in (.2,.1,.05):
    for sched,start in [('reference',0.),('early',round(first)),('late',round(late))]:
     r,h=model(kind,dt,supply,sched,start,0. if sched=='reference' else 8.);endpoints.append(r)
     for v in h:v.update(kind=kind,dt=dt,supply=supply,schedule=sched)
     traces.extend(h)
 df=pd.DataFrame(endpoints);df.to_csv(out/'endpoints.csv',index=False);pd.DataFrame(traces).to_csv(out/'trajectories.csv',index=False)
 qa=dict(conditions=len(df),baseline_cases=int(sum(df.schedule=='reference')),max_mass_ledger=float(df.ledger_error.max()),max_resource_error=float(df.resource_error.max()),max_baseline_dynamic_qs_error=float(df[df.schedule=='reference'].dynamic_minus_qs.abs().max()),max_pulse_dynamic_qs_difference=float(df[df.schedule!='reference'].dynamic_minus_qs.abs().max()),scope='Time-dependent quasi-steady engine and delayed-fate diagnostic on same gross CT input; diagnostic does not feed back. Model units, no animal validation.')
 assert qa['max_mass_ledger']<1e-8 and qa['max_resource_error']<1e-8 and qa['max_baseline_dynamic_qs_error']<1e-8
 (out/'qa.json').write_text(json.dumps(qa,indent=2));print(json.dumps(qa,indent=2));print(df[df.dt==.1][['kind','supply','schedule','start','gross_ct','pulse_ct','qs_retained','dynamic_retained','dynamic_minus_qs','restored','other_restored','gross_all']].to_string(index=False))
