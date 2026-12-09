"""v1.5 synthetic assimilation: frozen v1.4 checks + senescence niche alternatives."""
from legacy_protocols import *
from itertools import product
BASE=replace(BASE,vegf_mode='resolution',scar_mode='state-dependent')
def niche(p,case):
 c=Circuit(p);c.injure();l=c.L[0]
 while l.phase=='wound' and c.t<35:c.step()
 assert l.onset is not None
 # Intervention at blastema onset. Not a translation of animal dose/time.
 if case in ('deplete','rescue'):l.controls['sen_induction']=0;l.controls['sen_clear_add']=1.
 if case=='rescue':l.controls['wnt_late_add']=1.
 if case=='wnt_block':l.controls['wnt_late']=0.
 if case=='gain':l.S=.85
 if case=='late_immune':l.controls['immune']=0.
 rows=[]
 for delta in (0,2,6,10,20,40,60):
  c.advance(round((l.start+l.onset+delta-c.t)/p.dt)*p.dt)
  rows.append(dict(case=case,delta=delta,**c.row(),balance=max(map(abs,c.balance()))))
 return rows
ncases=['normal','deplete','rescue','wnt_block','gain','late_immune']
def nc(r):
 a=lambda case,t:next(x for x in r if x['case']==case and x['delta']==t)
 n=a('normal',6);d=a('deplete',6);w=a('rescue',6)
 return dict(transient_induction=n['senescence']>a('normal',0)['senescence']+.1,normal_resolution=a('normal',60)['senescence']<.01,immune_dependent_clearance=a('late_immune',40)['senescence']>a('normal',40)['senescence']+.1,depletion_impairs_growth=d['restored']<n['restored']-.03,downstream_rescue=w['restored']>d['restored']+.03 and w['restored']>=n['restored']-.03,wnt_block_impairs=a('wnt_block',6)['restored']<n['restored']-.03,gain_promotes=a('gain',2)['restored']>a('normal',2)['restored']+.005)

p=BASE
r=[x for case in ncases for x in niche(p,case)]
old={case:run(p,case) for case in cases}
oldveg=[x for case in ('control','strong','release','vascular_only','partial') for x in vegf_case(p,case)]
a=checks(old)|check_new(oldveg,old)|nc(r)
assert len(a)==29 and all(a.values()),a
(O/'regression_qa.json').write_text(json.dumps(a,indent=2))
print('29/29',max(x['balance'] for x in r+list(old.values())+oldveg))
