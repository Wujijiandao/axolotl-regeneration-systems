import json
from dataclasses import replace
from functools import partial
from pathlib import Path
import regression as r,legacy_protocols as lp,audit as a
from integrated import Integrated
from coupled import Coupled
from engine import Circuit
O=Path(__file__).parent/'results'
def assess(factory,dt=.2):
    r.Circuit=lp.Circuit=a.Circuit=factory;p=replace(r.BASE,dt=dt)
    n=[x for c in r.ncases for x in r.niche(p,c)]
    o={c:lp.run(p,c) for c in lp.cases};v=[x for c in ('control','strong','release','vascular_only','partial') for x in lp.vegf_case(p,c)]
    _,adr=a.evaluate(p);q=lp.checks(o)|lp.check_new(v,o)|r.nc(n)|adr
    return q,{c:next(x for x in n if x['case']==c and x['delta']==6)['restored'] for c in ('normal','deplete','rescue','wnt_block')}, max(x['balance'] for x in n+list(o.values())+v)
if __name__=='__main__':
 rows=[]
 for k in (.1,.25,.5):
    q,n,b=assess(partial(Coupled,coupling=k));rows.append(dict(geometry='v20',fraction=k,law='grid',passed=sum(q.values()),failed=[x for x in q if not q[x]],readout=n,balance=b));print(rows[-1],flush=True)
 for geometry in ('fixed','fraction'):
  for f in ((.25,) if geometry=='fixed' else (.15,.25,.35,.5,.65,.8)):
   for law in ('overlap','sqrt','saturating','permission'):
    q,n,b=assess(partial(Integrated,geometry=geometry,fraction=f,law=law));rows.append(dict(geometry=geometry,fraction=f,law=law,passed=sum(q.values()),failed=[x for x in q if not q[x]],readout=n,balance=b));print(rows[-1],flush=True)
 (O/'search.json').write_text(json.dumps(rows,indent=2))
