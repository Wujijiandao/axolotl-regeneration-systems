"""Dual-ended adrenergic signalling assimilation; synthetic circuit times are not dpa."""
from engine import Circuit
from legacy_protocols import BASE,run,cases,checks,vegf_case,check_new,save
from dataclasses import replace
from pathlib import Path
import csv,json,math
O=Path(__file__).parent/'results'; O.mkdir(exist_ok=True)
BASE=replace(BASE,vegf_mode='resolution',scar_mode='state-dependent')
def protocol(p,case):
 c=Circuit(p)
 if case in ('agonist_only','source_den_agonist','receiver_den_agonist','agonist_injury'):c.alpha_agonist=1.8
 if case=='sympathetic_block':c.sympathetic=0.
 if case=='alpha_block':c.alpha2a=0.
 if case in ('receiver_den','receiver_den_agonist'):c.remote_nerve[0]=0.
 if case=='remote_mtor_block':c.remote_mtor[0]=0.
 if case!='agonist_only' and case!='naive':c.injure(1,5,{'nerve':0.} if case in ('source_den','source_den_agonist') else {'beta':0.} if case=='beta_block' else {})
 c.advance(10);x=c.row(0);x.update(case=case,injured_translation=c.row(1)['translation'],balance=max(map(abs,c.balance())))
 return x
names=['naive','normal','agonist_only','source_den','receiver_den','source_den_agonist','receiver_den_agonist','sympathetic_block','alpha_block','remote_mtor_block','beta_block','agonist_injury']
def evaluate(p):
 r={k:protocol(p,k) for k in names};a=lambda k:r[k]['remote_alpha']; n=a('normal');eq=lambda x,y:abs(x-y)<1e-9
 q={'injury_induced':n>a('naive')+.01,'agonist_alone_insufficient':eq(a('agonist_only'),a('naive')),'source_innervation':a('source_den')<.05*n,'receiver_innervation':a('receiver_den')<.05*n,'source_den_no_agonist_rescue':a('source_den_agonist')<.05*n,'receiver_den_no_agonist_rescue':a('receiver_den_agonist')<.05*n,'sympathetic_dependence':a('sympathetic_block')<.05*n,'alpha2a_dependence':a('alpha_block')<.05*n,'remote_mtor_dependence':a('remote_mtor_block')<.05*n,'beta_not_required_remote':eq(a('beta_block'),n),'agonist_with_injury':a('agonist_injury')>n,'local_beta_translation':r['beta_block']['injured_translation']<r['normal']['injured_translation'],'local_alpha_translation':r['alpha_block']['injured_translation']<r['normal']['injured_translation']}
 return r,q
rows=[]; detail=[]
for mode in ['legacy','source','receiver','dual','dual_mtor']:
 for local in [False,True]:
  p=replace(BASE,adr_gate=mode,adr_local_alpha=local);r,q=evaluate(p)
  rows.append(dict(mode=mode,local_alpha=local,passes=sum(q.values()),total=len(q),added_states=0,**q))
  detail.extend(dict(mode=mode,local_alpha=local,**x) for x in r.values())
save('adr_structures.csv',rows);save('adr_protocols.csv',detail)
selected=[r for r in rows if r['passes']==r['total']];assert len(selected)==1,selected
# check delayed second injury, same model clock; no biological calibration
p=replace(BASE,adr_gate='dual_mtor',adr_local_alpha=True)
traj=[]
for delay in (0,7,14,28,56):
 for primed in (False,True):
  c=Circuit(p)
  if primed:c.injure(1)
  c.advance(delay);before=c.L[0].primed;c.injure(0);c.advance(90);r=c.row(0)
  traj.append(dict(delay_model_units=delay,prior_injury=primed,preexisting_prime=before,onset=r['onset'],completed_at=r['completed_at'],balance=max(map(abs,c.balance()))))
save('delay_sensitivity.csv',traj)
# exact same qualitative tests at half step
r1,q1=evaluate(p);r2,q2=evaluate(replace(p,dt=p.dt/2));assert q1==q2 and all(q1.values())
qa={'selected':selected,'new_passes':sum(q1.values()),'half_step_same_boolean':q1==q2,'max_ledger_residual':max([x['balance'] for x in detail+traj]+[x['balance'] for x in r2.values()]),'max_priming_step_difference':max(abs(r1[k]['remote_alpha']-r2[k]['remote_alpha']) for k in names)}
(O/'adr_qa.json').write_text(json.dumps(qa,indent=2));print(json.dumps(qa,indent=2))
