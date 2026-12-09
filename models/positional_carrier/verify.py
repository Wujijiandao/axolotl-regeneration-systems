from run_carrier import *
if __name__=='__main__':
 cfg=list(itertools.product(CLS,('direct','arrival'),(.2,.1)))
 with ProcessPoolExecutor(max_workers=4) as ex:
    out=[]
    for r in ex.map(regression,cfg):
        out.append(r);(P/'regressions.json').write_text(json.dumps(out,indent=2));print(r['kind'],r['mode'],r['dt'],sum(r['checks'].values()),flush=True)
