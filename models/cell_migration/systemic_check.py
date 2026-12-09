"""Repeat sampled ordinary single/double-injury conditions in both candidates."""
from run import *
def task(z):
 kind,mode,dt,supply,n=z
 x=factory(kind,mode)(replace(BASE,dt=dt,supply=supply))
 for i in range(n):x.injure(i,5,{})
 x.advance(100);l=x.L[0]
 return dict(kind=kind,mode=mode,dt=dt,supply=supply,n=n,onset=l.onset,completion=l.completed_at,balance=max(map(abs,x.balance())))
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as ex:r=list(ex.map(task,itertools.product(CL,('baseline','direct','arrival'),(.2,.1),(.25,.30,1.),(1,2))))
 with (P/'systemic_check.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
