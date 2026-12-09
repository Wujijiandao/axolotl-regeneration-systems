from pathlib import Path
import sys
import pandas as pd
p=Path(__file__).resolve().parents[1]/'experiments/coupled_remodeling'
sys.path.insert(0,str(p))
from spatial_transport import run
a=run(('scar',.2,12,1.,'off',.004,True))
q=pd.read_csv(p/'transport_results.csv'); b=q[(q.dt==.2)&(q.n==12)&(q.supply==1)&(q.transport=='off')&(q.repair_rate_second==.004)&q.carrier_feedback].iloc[0]
keys=['day20_distal','second_mass','loss2','initial2_cv','second_gross']; d=max(abs(a[k]-b[k]) for k in keys); print('Selected endpoint maximum difference:',d); assert d<1e-9
