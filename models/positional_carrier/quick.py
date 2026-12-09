from run_carrier import *
if __name__=='__main__':
    cfg=[('scar','arrival',.1),('scar','arrival',.2),('memory','direct',.1),('memory','direct',.2)]
    tasks=[(*c,a,m,r) for c in cfg for a in (0.,.25,1.) for m,r in (('identity_only',False),('density',False),('density',True))]
    rs=[]
    with ProcessPoolExecutor(max_workers=4) as ex:
        for a,b in ex.map(simulate,tasks):
            rs.append((a,b));write('protocols.csv',[a for a,b in rs]);write('trajectories.csv',[r for a,b in rs for r in b]);print(len(rs),a['kind'],a['dt'],a['availability'],a['carrier'],a['rescue'],a['completion'],flush=True)
