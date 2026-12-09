from run_carrier import *
if __name__=='__main__':
 cfg=list(itertools.product(CLS,('direct','arrival'),(.2,.1)))
 with ProcessPoolExecutor(max_workers=4) as ex:
    write('supply.csv',list(ex.map(supply,[(*c,s,n) for c in cfg for s in (.25,.3,1.) for n in (1,2)])));print('supply done',flush=True)
    write('pulse.csv',list(ex.map(pulse,[(*c,t) for c in cfg for t in (1.,3.)])));print('pulse done',flush=True)
