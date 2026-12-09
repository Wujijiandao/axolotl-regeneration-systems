from search import assess,r
from transition import Transition
from functools import partial
from dataclasses import replace
from pathlib import Path
import json,itertools,sys
O=Path(__file__).parent/'results'
def save(n,x): (O/n).write_text(json.dumps(x,indent=2))
def test(factory,dt=.2,cut=5,case='normal'):
 c=factory(replace(r.BASE,dt=dt));c.injure(cut=cut);l=c.L[0]
 while l.phase=='wound' and c.t<35:c.step()
 if case in ('missing','missing_release'):l.controls['posterior']=0.
 if case=='vegf':l.controls['vegf']=0.
 if case=='nerve':l.controls['nerve']=0.
 if case=='aa':l.controls['aa_transport']=0.
 c.advance(25);mid=c.diagnostics()
 if case=='missing_release':l.controls['posterior']=1.
 c.advance(75);end=c.diagnostics()
 return dict(case=case,dt=dt,cut=cut,mid_stage=mid['stage'],mid_width=mid['width'],mid_sensor=mid.get('sensor'),**end)
if __name__=='__main__':
 rows=[]; modes=sys.argv[1:] or ['clock','low_flux','field','gated']
 for mode,tau in itertools.product(modes,(1.,2.,4.)):
  f=partial(Transition,mode=mode,tau=tau)
  q,n,b=assess(f);x=[test(f,case=c) for c in ('normal','missing','missing_release','vegf','nerve','aa')]
  checks={'normal_completion':x[0]['stage']=='complete','missing_source_no_bypass':x[1]['stage']=='blastema','release_without_reinjury':x[2]['mid_stage']=='blastema' and x[2]['stage']=='complete','vegf_no_false_transition':x[3]['stage']=='blastema','nerve_no_false_transition':x[4]['stage']=='blastema','aa_no_false_transition':x[5]['stage']=='blastema'}
  row=dict(mode=mode,tau=tau,passed=sum(q.values()),failed=[k for k in q if not q[k]],stress_checks=checks,stress_pass=sum(checks.values()),readout=n,regression_balance=b,cases=x);rows.append(row);save('search_'+modes[0]+'.json',rows);print(mode,tau,row['passed'],row['stress_pass'],x[0]['transition'],x[0]['width_fraction'],flush=True)
