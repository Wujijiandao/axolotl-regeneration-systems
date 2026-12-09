"""New limited common-engine smoke study. Not a biological or full regression test."""
import sys, json, csv
from pathlib import Path
from dataclasses import replace
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'models/physiology/integrated'))
from bridge import PermissiveMemory, BridgeScar, BASE
from neutral import KW

def run(cls, dt, condition):
    kw=dict(vascular_cost=.1,rate=5.) if cls is PermissiveMemory else dict(KW,sensitivity=0.)
    x=cls(replace(BASE,dt=dt),**kw)
    # Common fixed geometry; distinguish injury demand and support controls.
    controls={'normal':{}, 'vascular':{'vascular':.2}, 'AA':{'aa_transport':0.}, 'immune':{'immune':0.}, 'joint_vascular_AA':{'vascular':.2,'aa_transport':0.},'two_limbs':{}}[condition]
    x.injure(0,5,controls)
    if condition=='two_limbs': x.injure(1,5,{})
    x.advance(70)
    l=x.L[0]
    return dict(branch=cls.__name__,dt=dt,condition=condition,phase=l.phase,onset=l.onset,completion=l.completed_at,restored=sum(l.mass[5:])/7,second_restored=sum(x.L[1].mass[5:])/7 if condition=='two_limbs' else None,vascular=x.ports(l).get('vascular_density'),balance=max(map(abs,x.balance())))

if __name__=='__main__':
    rows=[run(c,dt,k) for c in (PermissiveMemory,BridgeScar) for dt in (.2,.1) for k in ('normal','vascular','AA','immune','joint_vascular_AA','two_limbs')]
    assert max(r['balance'] for r in rows)<1e-8
    assert all(0<=r['restored']<=1+1e-10 for r in rows)
    with (P/'reference_physiology.csv').open(newline='') as f:
        reference=list(csv.DictReader(f))
    assert len(reference)==len(rows)
    maxdiff=0.
    for actual, expected in zip(rows,reference):
        for key,value in actual.items():
            old=expected[key]
            if isinstance(value,(float,int)):
                maxdiff=max(maxdiff,abs(float(value)-float(old)))
            elif value is None:
                assert old==''
            else:
                assert str(value)==old,(key,value,old)
    assert maxdiff<1e-8,maxdiff
    print(f'Common physiology: {len(rows)} conditions; maximum endpoint difference: {maxdiff:.17g}')
