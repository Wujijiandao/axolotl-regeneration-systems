"""Exploratory delayed PDGFR blockade; not a published animal protocol."""
from run import *
def work(task):
 kind,mode,dt,tblock=task;x=factory(kind,mode)(replace(BASE,dt=dt));x.injure(0,5,{});l=x.L[0];at=None
 for n in range(round(100/dt)):
  if n==round(tblock/dt):
   assert l.onset is None
   at=getattr(x,'arrival',[None])[0];l.controls['pdgfr']=0.
  x.step()
 return dict(kind=kind,mode=mode,dt=dt,block_at=tblock,arrival_at_block=at,closure=l.W,onset=l.onset,completion=l.completed_at,restored=sum(l.mass[5:])/7,balance=max(map(abs,x.balance())))
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as ex:r=list(ex.map(work,itertools.product(CL,('direct','arrival'),(.2,.1),(1.,3.))))
 with (P/'pulse.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
