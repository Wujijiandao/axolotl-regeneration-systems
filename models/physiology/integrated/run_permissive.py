import csv,itertools
from concurrent.futures import ProcessPoolExecutor
from bridge import *
def work(q):
 dt,cut,case,permit=q;ctrl={'ERKi':{'erk_activity':.2},'CYPi':{'cyp_activity':.1},'RA':{'ra_add':.5},'control':{},'ERKi_RA':{'erk_activity':.2,'ra_add':.5}}[case];x=PermissiveMemory(replace(BASE,dt=dt),vascular_cost=.1,rate=5.,permit=permit);x.injure(0,cut,ctrl);l=x.L[0]
 while l.phase=='wound' and x.t<40:x.step()
 x.advance(5);cy,ra,_,_=x.ra[0];row=dict(dt=dt,cut=cut,case=case,permit=permit,ERK=x.erk[0][0],CYP=cy,RA=ra,prox=x.prox_read[0],dist=x.dist_read[0],onset=l.onset,mid_mass=x.row()['restored']);l.controls.update(erk_activity=1.,cyp_activity=1.,ra_add=0.);x.advance(100);row.update(phase=l.phase,completion=l.completed_at,closure=max(map(abs,x.balance())));return row
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as ex:r=list(ex.map(work,itertools.product((.2,.1,.05),(4,8),('control','ERKi','CYPi','RA','ERKi_RA'),(False,True))))
 with (P/'results/permissive.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
 print(len(r))
