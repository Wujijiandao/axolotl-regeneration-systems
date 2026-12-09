"""Synthetic qualitative compatibility audit. Times are dimensionless, not dpa."""
from engine import Circuit,Params
from dataclasses import replace
from itertools import product
from pathlib import Path
import csv,json,math
O=Path(__file__).parent/'results';O.mkdir(exist_ok=True)
BASE=Params(dt=.2,blastema_threshold=1.9749277618509202)
# v1.3 regression protocols and checks retained, not reoptimized
def run(p,case):
 c=Circuit(p);l=c.L[0]
 if case in ('pituitary_loss','hormone_rescue'):c.pituitary=0.;c.H=0.;c.hormone_add=.65 if case=='hormone_rescue' else 0.
 if case in ('remote','remote_alpha_block'):
  c.alpha2a=0. if case=='remote_alpha_block' else 1.;c.injure(1,5);c.advance(10)
 ctl=dict(early_immune={'immune':0},immune_recovery={'immune':0},rechallenge={'immune':0},denervated={'nerve':0},nrg_rescue={'nerve':0,'nrg_add':1},nrg_block={'nrg_signal':0},aa_block={'aa_transport':0},areg={'areg_quality':.2},prlr_loss={'prlr':0},beta_block={'beta':0}).get(case,{})
 c.injure(0,5,ctl)
 if case=='late_immune':
  while l.phase=='wound' and c.t<35:c.step()
  l.controls['immune']=0;c.advance(70)
 elif case in ('immune_recovery','rechallenge'):
  c.advance(20);l.controls['immune']=1;c.advance(50)
  if case=='rechallenge':c.injure(0,4,{});c.advance(70)
 else:c.advance(70)
 r=c.row(0);r['balance']=max(map(abs,c.balance()));return r
cases=['normal','early_immune','late_immune','immune_recovery','rechallenge','denervated','nrg_rescue','nrg_block','aa_block','areg','remote','remote_alpha_block','beta_block','pituitary_loss','hormone_rescue','prlr_loss']
def checks(r):
 n=r['normal'];f=lambda c:r[c]['phase']=='complete';b=lambda c:r[c]['phase']=='blocked';on=lambda c:r[c]['onset'] if r[c]['onset'] is not None else 1e6
 return {'normal':f('normal'),'early_immune_closure_no_blastema':b('early_immune') and r['early_immune']['closure']>.99,'late_immune_completion':f('late_immune') and r['late_immune']['completed_at']>n['completed_at'],'immune_recovery_no_auto_restart':b('immune_recovery'),'rechallenge':f('rechallenge'),'denervation':b('denervated'),'NRG_rescue':f('nrg_rescue'),'NRG_block':b('nrg_block'),'AA_transport_block':not f('aa_block'),'AREG_impairment':on('areg')>on('normal'),'priming_faster':f('remote') and on('remote')<on('normal') and r['remote']['completed_at']<n['completed_at'],'alpha_block_reduces_priming':r['remote_alpha_block']['remote_alpha']<r['remote']['remote_alpha'],'pituitary_impairment':r['pituitary_loss']['pattern_proxy']<n['pattern_proxy'],'partial_hormone_rescue':r['pituitary_loss']['pattern_proxy']<r['hormone_rescue']['pattern_proxy']<n['pattern_proxy'],'PRLR_pattern_proxy':r['prlr_loss']['pattern_proxy']<n['pattern_proxy']}
def save(name,rows):
 with (O/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def vegf_case(p,case):
 c=Circuit(p);c.injure();l=c.L[0];c.advance(3)
 if case in ('strong','release'):l.controls['vegf']=0.
 if case=='vascular_only':l.controls['vascular']=.2
 if case=='partial':l.controls['vegf']=.7
 rows=[]
 for t in (11,19,22,33,70):
  c.advance(t-c.t if abs(t-c.t)>1e-8 else 0.)
  rows.append(dict(case=case,**c.row(),balance=max(map(abs,c.balance()))))
  if t==19 and case=='release':l.controls['vegf']=1.
 return rows

def check_new(r,old):
 a=lambda case,t:next(x for x in r if x['case']==case and abs(x['t']-t)<1e-6)
 n=a('control',22);s=a('strong',22);rel=a('release',70)
 return dict(blastema_preserved=s['onset'] is not None,progression_impaired=s['restored']<n['restored']-.3,release_without_injury=rel['phase']=='complete' and rel['onset'] is not None,persistent_wound_marker=a('strong',11)['wound_response']>a('control',11)['wound_response']+.3,vascular_reduction_compatible=a('vascular_only',70)['phase']=='complete',partial_signal_compatible=a('partial',70)['phase']=='complete',persistent_scar_proxy=old['immune_recovery']['D']>old['normal']['D']+.04)
