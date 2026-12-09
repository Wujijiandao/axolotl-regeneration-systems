"""Exploratory two-region resorption model, inspired by Aires et al. 2026.
Normalized susceptible-substrate units, NOT measured length/mass or calibrated molecular concentrations.
Signal/effector exchange are competing phenomenological couplings; no inference of actual transport mechanism.
"""
from pathlib import Path
import numpy as np, itertools, csv, json
from scipy.integrate import solve_ivp
OUT=Path(__file__).parent
# Regional substrate capacities not fitted. Epi endogenous source suppressed as idealized control.
PROTOCOLS={'dia_dia':([.45,.45],[1.,1.]),'epi_epi':([.12,.12],[0.,0.]),'staggered':([.45,.12],[1.,0.]),'epi_signal_pulse':([.12,.12],[0.,0.]),'staggered_no_effector':([.45,.12],[1.,0.])}
MODES={'independent':(0,0),'signal_exchange':(1,0),'effector_exchange':(0,1),'both':(1,1)}
def run(mode,protocol,diff,half,source,rtol):
    d0,c=map(np.array,PROTOCOLS[protocol]); sq,so=MODES[mode]; dq,do=diff*sq,diff*so
    kq=np.log(2)/half; ko=np.log(2)/3.; beta=.7; kr=.22
    if protocol=='staggered_no_effector': beta=0.
    # D, Q, O, removed, cumulative source, cumulative q-decay, cumulative O generation and O-decay
    y0=np.r_[d0,np.zeros(6),np.zeros(4)]
    def rhs(t,y):
        D=np.maximum(y[:2],0.);Q=np.maximum(y[2:4],0.);O=np.maximum(y[4:6],0.)
        # Same initial strength; alternative source is prescribed transient exponential.
        src=2*c*(D if source=='substrate' else d0*np.exp(-t/8.))
        if protocol=='epi_signal_pulse':src=src+np.array([.55,0.])*np.exp(-t/3.)
        rec=beta*Q**2/(.15**2+Q**2); rem=kr*O*D
        return np.r_[-rem,src-kq*Q+dq*(Q[::-1]-Q),rec-ko*O+do*(O[::-1]-O),rem,src.sum(),kq*Q.sum(),rec.sum(),ko*O.sum()]
    t=np.linspace(0,60,601); sol=solve_ivp(rhs,(0,60),y0,t_eval=t,method='LSODA',rtol=rtol,atol=rtol*.01)
    assert sol.success,sol.message
    z=sol.y; mass=float(np.max(np.abs(z[:2]+z[6:8]-d0[:,None]))); qbal=float(np.max(np.abs(z[2:4].sum(axis=0)-z[8]+z[9]))); obal=float(np.max(np.abs(z[4:6].sum(axis=0)-z[10]+z[11])))
    assert min(z[:8].ravel())>-1e-7 and max(mass,qbal,obal)<1e-6
    return dict(mode=mode,protocol=protocol,exchange=diff,signal_half_life=half,source=source,peak_q1=float(z[2].max()),peak_q2=float(z[3].max()),peak_o1=float(z[4].max()),peak_o2=float(z[5].max()),removed1_t18=float(z[6,180]),removed2_t18=float(z[7,180]),removed1_t60=float(z[6,-1]),removed2_t60=float(z[7,-1]),q1_t60=float(z[2,-1]),q2_t60=float(z[3,-1]),o1_t60=float(z[4,-1]),o2_t60=float(z[5,-1]),late_removal=float((z[6:8,-1]-z[6:8,500]).sum()),mass_error=mass,signal_balance=qbal,effector_balance=obal)
if __name__=='__main__':
    rows=[]; maxdiff=0
    for args in itertools.product(MODES,PROTOCOLS,[.05,.2,.8],[1.,4.],['substrate','pulse']):
        a=run(*args,1e-7);b=run(*args,1e-9); rows.append(b)
        maxdiff=max(maxdiff,*[abs(a[k]-b[k]) for k in ('removed1_t18','removed2_t18','removed1_t60','removed2_t60','peak_o1','peak_o2','peak_q1','peak_q2')])
    p=OUT/'results.csv'
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    qa={'conditions':len(rows),'solves':2*len(rows),'max_mass_error':max(r['mass_error'] for r in rows),'max_signal_balance':max(r['signal_balance'] for r in rows),'max_effector_balance':max(r['effector_balance'] for r in rows),'max_tolerance_difference':maxdiff,'scope':'Independent normalized reduced model; not joint engine, no fitted biological parameters or gene expression predictions. DOI 10.1038/s41467-026-78607-5.'}
    (OUT/'qa.json').write_text(json.dumps(qa,indent=2)); print(qa)
    for r in rows:
        if r['exchange']==.2 and r['signal_half_life']==4 and r['source']=='substrate' and r['protocol'] in ['staggered','epi_epi','epi_signal_pulse']:
            print(r['mode'],r['protocol'],*(round(r[k],6) for k in ('peak_q2','peak_o2','removed2_t18','removed2_t60','late_removal')))
    for m in MODES:
        ss=[r for r in rows if r['mode']==m and r['protocol']=='staggered'];print('range',m, min(r['peak_o2'] for r in ss),max(r['peak_o2'] for r in ss),min(r['peak_q2'] for r in ss),max(r['peak_q2'] for r in ss))
    for s in ['substrate','pulse']:
        ss=[r for r in rows if r['mode']=='signal_exchange' and r['protocol']=='staggered' and r['source']==s];print('source',s, 'remaining dia', min(.45-r['removed1_t60'] for r in ss), max(.45-r['removed1_t60'] for r in ss),'late loss',min(r['late_removal'] for r in ss),max(r['late_removal'] for r in ss))
