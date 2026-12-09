"""Separate observed phenotype audit from unchanged legacy blocked-label tests."""
from bridge import *
from neutral import KW
from functools import partial
import legacy_protocols as lp
import csv
out=[]
for dt in (.2,.1,.05):
 lp.Circuit=partial(BridgeScar,**dict(KW,sensitivity=0.));p=replace(BASE,dt=dt)
 for case in ('normal','early_immune','immune_recovery','denervated','nrg_block','rechallenge'):
  r=lp.run(p,case);expected=case in ('normal','rechallenge');passed=(r['phase']=='complete') if expected else (r['onset'] is None and r['closure']>.99 and r['restored']<1e-8)
  out.append(dict(dt=dt,case=case,expected_completion=expected,phase=r['phase'],onset=r['onset'],closure=r['closure'],restored=r['restored'],functional_pass=passed,balance=r['balance']))
with (P/'results/functional.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('functional',sum(r['functional_pass'] for r in out),len(out))
