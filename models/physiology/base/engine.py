"""Reduced regeneration-only circuit; all quantities dimensionless, not fitted.
No predicted anatomy or molecular concentrations. Run.py defines synthetic protocols.
"""
from dataclasses import dataclass, field, asdict
import math

@dataclass(frozen=True)
class Params:
    dt: float=.1
    damage: float=.35
    overlap: float=1.0
    repair: float=.014
    production_damage: float=.07
    production_repair: float=.025
    scar: float=.14
    scar_decay: float=.008
    prime: float=.65
    prime_decay: float=.08
    recruit: float=.55
    blastema_threshold: float=2.2
    window: float=16
    growth: float=.7
    logic: str='min'
    history: str='both'
    supply: float=1
    endocrine_branch: bool=True
    staged: bool=True
    rescue: str="max"
    latch: bool=True
    endocrine_early: bool=False
    late_immune: float=.35
    vegf_mode: str="both" # direct, resolution, parallel, both, null
    wound_tau: float=2.0
    scar_mode: str="constant" # constant or state-dependent
    scar_link: float=0.0 # candidate coupling D to wound resolution
    sen_mode: str='mediated' # null, negative, independent, mediated
    sen_clear: str='immune' # constant, immune
    sen_source: float=.45
    sen_decay: float=.35
    sen_pulse: float=10.
    sen_gain: float=.5
    adr_gate: str="dual_mtor" # legacy, source, receiver, dual, dual_mtor
    adr_local_alpha: bool=True


@dataclass
class Limb:
    mass: list=field(default_factory=lambda:[1.]*12)
    # functional integrity at retained tissue sites, not cell counts
    support: list=field(default_factory=lambda:[[1.,1.,1.,0.] for _ in range(12)])
    phase: str='intact'
    cut: int=5
    age: float=0.
    B: float=0.
    W: float=1.
    onset: float|None=None
    start: float=0.
    controls: dict=field(default_factory=dict)
    removed: float=0.
    primed: float=0.
    pattern: float=0.
    completed_at: float|None=None
    wound_response: float=0. # normalized early wound program proxy, not AREG concentration
    S: float=0. # local senescent niche proxy, not fraction or absolute cell number

class Circuit:
    def __init__(self,p=Params()):
        assert p.dt>0 and p.overlap>0 and p.logic in ('min','product') and p.history in ('both','local','systemic','none')
        self.p=p; self.t=0.; self.R=[14.,12.]; self.P=1.; self.A=0.; self.H=1.; self.pituitary=1.; self.hormone_add=0.; self.alpha2a=1.; self.sympathetic=1.; self.remote_nerve=[1.]*4; self.remote_mtor=[1.]*4; self.alpha_agonist=1.
        self.L=[Limb() for _ in range(4)]
        self.ledger={k:[0.,0.] for k in ('in','maintenance','wound','repair','growth')}
        self.events=[]
    def injure(self,i=0,cut=5,controls=None):
        assert 1<=cut<=11
        l=self.L[i]; p=self.p; l.removed=sum(l.mass[cut:]); l.mass[cut:]=[0.]*(12-cut)
        # removed support sites are cleared (not a persistent scar at absent tissue)
        l.support[cut:]=[[1.,1.,1.,0.] for _ in range(12-cut)]
        if p.history in ('both','local'):
            for j in range(cut):
                k=math.exp(-(cut-1-j)/p.overlap); n,m,e,d=l.support[j]
                l.support[j]=[n*(1-p.damage*k),m*(1-.65*p.damage*k),e*(1-.85*p.damage*k),d+(1-d)*p.scar*k]
        if p.history in ('both','systemic'): self.P*=1-p.production_damage
        source_gate=1.
        if p.adr_gate in ('source','dual','dual_mtor'):
            source_gate=(controls or {}).get('nerve',1.)*(controls or {}).get('source_nerve',1.)*self.sympathetic
        self.A=min(2.,self.A+p.prime*source_gate); self.H=min(2.,self.H+.35*self.pituitary); l.pattern=0.; l.completed_at=None
        l.wound_response=1.;l.phase='wound';l.cut=cut;l.age=0.;l.B=0.;l.W=0.;l.start=self.t;l.onset=None;l.controls=controls or {}
        self.events.append(dict(t=self.t,limb=i,cut=cut,removed=l.removed,controls=l.controls.copy()))
    def take(self,req,kind):
        f=min([1.]+[r/q for r,q in zip(self.R,req) if q>0]);
        for k,q in enumerate(req):
            self.R[k]-=q*f;self.ledger[kind][k]+=q*f
        return f
    def ports(self,l):
        n,m,e,d=l.support[l.cut-1];c=l.controls
        n*=c.get('nerve',1.)*c.get('nrg_signal',1.);u=c.get('nrg_add',0.)*c.get('nrg_signal',1.)
        n=n if self.p.rescue=='none' else max(n,u) if self.p.rescue=='max' else min(1.,n+u)
        m*=c.get('immune',1.);e*=c.get('epithelium',1.)*c.get('areg_quality',1.)
        wnt=c.get('wnt',1.); soft=c.get('softness',1.)
        aa=self.R[0]/(1+self.R[0])*c.get('aa_transport',1.)
        # shared adrenergic input, distinct remote alpha and local beta proxy;
        # algebraic gain/coefficients are hypotheses, not molecular measurements
        alpha=l.primed; beta=self.A*c.get('beta',1.)
        local_alpha=self.A*self.alpha2a*c.get("alpha_local",1.) if self.p.adr_local_alpha else 0.
        translation=aa*(1+.25*alpha+.25*beta+.25*local_alpha)*c.get('mtor',1.)
        factors=[n,m,e,wnt,soft,1-d]
        permissive=min(factors) if self.p.logic=='min' else math.prod(factors)
        # Endocrine enabled by default; effective hormone and local receptor proxy, uncalibrated.
        h=max(0.,min(2.,self.H+self.hormone_add)); endocrine=.25+.75*h if self.p.endocrine_branch else 1.
        shared=[n,e,1-d]; late=(min(shared) if self.p.logic=='min' else math.prod(shared))*(1-self.p.late_immune*(1-m)) if self.p.staged else permissive
        pattern_h=min(1.,h)*c.get('prlr',1.) if self.p.endocrine_branch else 1.
        vegf=c.get('vegf',1.);vascular_proxy=c.get('vascular',vegf)
        direct=vegf if self.p.vegf_mode in ('direct','parallel','both') else 1.
        resolution=(1-l.wound_response) if self.p.vegf_mode in ('resolution','both') else 1.
        # Wnt rescue is a downstream intervention, separate from the inherited early Wnt port.
        sn=min(1.,l.S/.5); wadd=c.get('wnt_late_add',0.); wlate=c.get('wnt_late',1.)
        eff=min(1.,sn+wadd)*wlate
        mode=self.p.sen_mode; g=self.p.sen_gain
        sg=1. if mode=='null' else (1-g*sn) if mode=='negative' else (1-g+g*sn) if mode=='independent' else (1-g+g*eff)
        return dict(senescence=l.S,sen_wnt=eff,sen_growth=sg,vegf=vegf,vascular_proxy=vascular_proxy,wound_response=l.wound_response,growth_gate=direct*resolution,N=n,M=m,E=e,D=d,Wnt=wnt,soft=soft,translation=translation,permit=permissive,endocrine=endocrine,remote_alpha=alpha,late=late,early_h=endocrine if self.p.endocrine_early else 1.,pattern_h=pattern_h)
    def advance(self,duration):
        n=round(duration/self.p.dt); assert abs(n*self.p.dt-duration)<1e-8
        for _ in range(n): self.step()
    def growth_request(self,l,v):
        p=self.p;dt=p.dt;return min(12-sum(l.mass),dt*p.growth*v['late']*v['translation']*v['endocrine']*v['growth_gate']*v['sen_growth'])
    def step(self):
        p=self.p;dt=p.dt
        self.A*=math.exp(-p.prime_decay*dt);self.H=self.pituitary+(self.H-self.pituitary)*math.exp(-.08*dt)
        for i,l in enumerate(self.L):
            gate=self.remote_nerve[i] if p.adr_gate in ('receiver','dual','dual_mtor') else 1.
            if p.adr_gate=='dual_mtor': gate*=self.remote_mtor[i]
            # Agonist is gain of injury-driven input, never a de novo injury signal.
            l.primed=max(0.,min(2.,l.primed+dt*(.15*self.A*self.alpha2a*self.alpha_agonist*gate*(l.phase in ('intact','complete'))-.09*l.primed)))
        self.P=1-(1-self.P)*math.exp(-p.production_repair*dt)
        for k,(cap,rate) in enumerate(zip([14.,12.],[.55,.42])):
            add=dt*p.supply*self.P*rate*max(0,1-self.R[k]/cap);self.R[k]+=add;self.ledger['in'][k]+=add
        self.take([.024*dt,.017*dt],'maintenance')
        wounds=[l for l in self.L if l.phase=='wound' or (l.phase=='blocked' and not p.latch)]; wf=self.take([.11*dt*len(wounds),.065*dt*len(wounds)],'wound')
        rd=sum(p.repair*dt*sum(1-x for x in s[:3]) for l in self.L for s in l.support[:l.cut if l.phase in ('wound','grow','blocked') else 12]);rf=self.take([.8*rd,.5*rd],'repair')
        for l in self.L:
            for s in l.support[:l.cut if l.phase in ('wound','grow','blocked') else 12]:
                for k in range(3):s[k]+=p.repair*dt*(1-s[k])*rf
                clear=1. if p.scar_mode=='constant' else (0. if l.phase=='blocked' else l.controls.get('immune',1.))
                s[3]*=math.exp(-p.scar_decay*dt*clear)
        for l in self.L:
            if l.phase in ('wound','grow','blocked'):
                v=self.ports(l); target=max(0.,min(1.,(1-v['vegf'] if p.vegf_mode in ('resolution','parallel','both') else 0.)+p.scar_link*v['D']))
                l.wound_response=target+(l.wound_response-target)*math.exp(-dt/p.wound_tau)
        # The pulse is keyed to the onset event, not to a prespecified successful endpoint.
        # Source and macrophage-dependent clearance are candidate reduced kinetics.
        for l in self.L:
            if p.sen_mode=='null': continue
            v=self.ports(l); c=l.controls
            since=self.t-l.start-(l.onset or 0.)
            source=p.sen_source if l.phase=='grow' and 0<=since<p.sen_pulse else 0.
            source*=c.get('sen_induction',1.)
            clear=p.sen_decay*(v['M'] if p.sen_clear=='immune' else 1.)+c.get('sen_clear_add',0.)
            rate=source+clear
            if rate>0:
                target=source/rate
                l.S=target+(l.S-target)*math.exp(-rate*dt)
        for l in wounds:
            l.age+=dt;v=self.ports(l);l.W=min(1,l.W+.6*wf*dt*min(1,v['translation']))
            # recruitment index, not biomass; wound closure is not synonymous with blastema
            l.B=max(0,l.B+dt*(p.recruit*l.W*v['permit']*v['translation']*v['early_h']*wf*(1-p.scar_link*v['D'])-.035*l.B))
            if l.B>=p.blastema_threshold: l.phase='grow';l.onset=l.age
            elif l.age>=p.window-1e-9:l.phase='blocked'
        # growth on a given deficit is a mass proxy, not autonomous morphogenesis.
        grows=[l for l in self.L if l.phase=='grow']; requests=[]
        for l in grows:
            v=self.ports(l);requests.append(self.growth_request(l,v))
        q=sum(requests); f=self.take([q,.65*q],'growth')
        for l,q in zip(grows,requests):
            amount=q*f
            for j in range(l.cut,12):
                inc=min(max(0,1-l.mass[j]),amount);l.mass[j]+=inc;amount-=inc
            l.pattern=min(1.,l.pattern+q*f/(12-l.cut)*self.ports(l)['pattern_h'])
            if sum(l.mass)>=12-1e-8:l.phase='complete';l.completed_at=self.t+dt-l.start
        self.t+=dt
    def row(self,i=0):
        l=self.L[i];return dict(t=self.t,limb=i,phase=l.phase,cut=l.cut,removed=l.removed,closure=l.W,blastema_index=l.B,onset=l.onset,restored=(sum(l.mass[l.cut:])/(12-l.cut)),Raa=self.R[0],Rlip=self.R[1],P=self.P,A=self.A,H=self.H,pattern_proxy=l.pattern,completed_at=l.completed_at,**self.ports(l))
    def balance(self):
        return [initial+self.ledger['in'][k]-sum(self.ledger[c][k] for c in ('maintenance','wound','repair','growth'))-self.R[k] for k,initial in enumerate([14.,12.])]
