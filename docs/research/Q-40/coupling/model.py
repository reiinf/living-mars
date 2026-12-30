"""Finite shared gas box + conditional interfaces. No Mars geometry or IX coupling."""
from pathlib import Path
import importlib.util, math, sys
from dataclasses import dataclass, replace
from scipy.optimize import brentq
BASE=Path(__file__).resolve().parents[2]
def load(name,path):
    p=importlib.util.spec_from_file_location(name,BASE/path);m=importlib.util.module_from_spec(p);sys.modules[name]=m;p.loader.exec_module(m);return m
q34=load('q40_q34','Q-34/coupled/model.py')
q38=load('q40_q38','Q-38/conduction/model.py')
ads=load('q40_q19','Q-19/thermal/adsorption.py')
R=q34.R; T0=273.15; RV=R/.01801528; CVW=1410.; LV=2501000.; UV0=LV-RV*T0; HSOL=-20000.

def hv(t): return UV0+CVW*t+RV*(T0+t)
def hc(t): return q34.CV*t+R*(T0+t)

@dataclass
class Gas:
    V:float; n:float; w:float; inert:float; E:float
    @classmethod
    def new(cls,V,pCO2,pH2O,pInert,T):
        n=pCO2*V/(R*T);w=pH2O*V/(RV*T);i=pInert*V/(R*T)
        return cls(V,n,w,i,(q34.CV*(n+i)+CVW*w)*(T-T0)+UV0*w)
    def state(self):
        if not all(math.isfinite(x) for x in (self.V,self.n,self.w,self.inert,self.E)) or min(self.V,self.n,self.w,self.inert)<0 or self.V<=0:raise ValueError('gas inventory')
        cap=q34.CV*(self.n+self.inert)+CVW*self.w
        if cap<=0:raise ValueError('empty gas with no thermal capacity')
        t=(self.E-UV0*self.w)/cap;T=t+T0
        if not 150<=T<=300:raise ValueError('gas temperature extrapolation')
        return t,self.n*R*T/self.V,self.w*RV*T/self.V

@dataclass
class Node:
    name:str;kind:str;w:float;s:float;n:float;E:float;cap:float;drykg:float=0.;kw:float=0.;lc:float=0.;la:float=0.;aw:float=.95;cold:float=1.;V:float=.005;slab:object=None;iso:str='J97'
    def phase(self,t,guard=True):
        if self.kind=='brine':
            if self.w==0 and self.s>0:raise ValueError('dry salt unsupported')
            if self.w>0 and self.s==0:raise ValueError('pure brine phase plateau unsupported; use frost box')
            i,v=q34.mix(self.w,self.s,t,True)
            if guard and v>.99*self.V:raise ValueError('brine receiver overflow')
            liquid=self.w-i
            if guard and self.s and (liquid<=0 or self.s/liquid/q34.MW>3.):raise ValueError('brine molality unsupported')
            return i,liquid
        return (self.w,0.) if self.kind=='frost' else (0.,0.)
    def energy(self,t):
        if self.kind=='brine':
            i,_=self.phase(t,False);return q34.phase.enthalpy(self.w,self.s,i,t,self.cap)+self.n*(q34.CVD*t+HSOL)
        if self.kind=='frost': return self.cap*t+self.w*(q34.phase.C_I*t-q34.phase.L)
        if self.kind=='ads': return self.cap*t+self.w*(q34.phase.C_I*t+LV-ads.Hads(self.iso))
        raise ValueError('kind')
    def bounds(self):return (-15.,10.) if self.kind=='brine' else (150.-T0,273.15-T0)
    def solve(self,f):
        # For salty brine, both endpoints satisfy concentration support by construction;
        # phase/geometry checked separately, including final state.
        lo,hi=self.bounds();return brentq(f,lo,hi,xtol=1e-10)
    def state(self):
        if not all(math.isfinite(x) for x in (self.w,self.s,self.n,self.E,self.cap,self.drykg,self.kw,self.lc,self.la,self.aw,self.cold,self.V)) or min(self.w,self.s,self.n,self.drykg,self.kw,self.lc,self.la)<0 or self.cap<=0 or self.V<=0 or not 0<self.aw<=1 or self.cold<=0:raise ValueError('node inventory')
        if self.kind!='brine' and (self.s or self.n):raise ValueError('unsupported salt/carbon outside brine')
        if self.kind=='ads' and self.w>self.drykg*ads.ISOS[self.iso]['AsM2PerKg']*ads.MW:raise ValueError('adsorbed mass beyond monolayer guard')
        t=self.solve(lambda t:self.energy(t)-self.E)
        i,l=self.phase(t);return t,i,l
    def snapshot(self):
        t,i,l=self.state();return dict(name=self.name,kind=self.kind,cap=self.cap,iso=self.iso,drykg=self.drykg,T=t+T0,water=self.w,salt=self.s,carbon=self.n,ice=i,liquid=l,solid_energy=self.slab.energy() if self.slab else 0.,solid_profile_C=self.slab.t.tolist() if self.slab else [],solid_node_capacity=self.slab.C if self.slab else 0.,node_energy=self.E)
    def asks(self,gas,dt):
        t,ice,liq=self.state();T=t+T0;_,pC,pW=gas.state()
        dc=dw=0.
        if self.kind=='brine':
            if self.lc and liq>0:
                m=self.s/liq/q34.MW
                H=q34.diss.henry(max(T0,T),m)*(self.cold if t<0 else 1.)
                dc=(H*pC*liq-self.n)*(-math.expm1(-self.lc*dt))
            elif liq<=0 and self.n:raise ValueError('carbon in unsupported dry brine')
            if self.kw:
                ps=ads.frost(T) if ice>0 else self.aw*ads.supercooled(T)
                dw=self.kw*(pW-ps)*dt
                # Conservative geometry and concentration guard before update.
                minliq=self.s/(3*q34.MW)
                # Preserve enough liquid at worst guarded temperature:
                # if ice present at −15C q34 liquidus enforces concentration itself;
                # water cannot be depleted past saturation of 3m.
                dw=max(dw,min(0.,minliq-self.w))
                # conservative all-ice volume margin, no salt displacement beyond initial
                dw=min(dw,max(0.,(.99*self.V-self.s/2160)*917-self.w))
        elif self.kind=='frost':dw=self.kw*(pW-ads.frost(T))*dt
        elif self.kind=='ads' and self.la:
            # strict Q19 branch; no saturation clipping or extrapolation.
            target=self.drykg*ads.qeq(self.iso,T,pW)
            dw=(target-self.w)*(-math.expm1(-self.la*dt))
        return max(dc,-self.n),max(dw,-self.w)
    def conduct(self):
        if self.slab:self.E,err=self.slab.advance(self.energy,self.E,self.solve);return err
        return 0.

def newnode(name,kind,T,w,s=0.,n=0.,cap=500.,**kw):
    v=Node(name,kind,w,s,n,0.,cap,**kw);v.E=v.energy(T-T0);v.state();return v

def inventory(g,nodes):
    return (g.n+math.fsum(n.n for n in nodes),g.w+math.fsum(n.w for n in nodes),math.fsum(n.s for n in nodes),g.E+math.fsum(n.E+(n.slab.energy() if n.slab else 0.) for n in nodes))

def exchange(g,nodes,dt):
    if dt<=0 or not math.isfinite(dt):raise ValueError('time step')
    if len({n.name for n in nodes})!=len(nodes):raise ValueError('distinct node names required')
    t,_,_=g.state();t0=[n.state()[0] for n in nodes];req=[n.asks(g,dt) for n in nodes]
    # deterministic proportional allocation of positive requests from the same pre-step reservoir.
    positive=[math.fsum(max(0.,r[j]) for r in req) for j in (0,1)]
    scales=[min(1.,a/b) if b else 1. for a,b in zip((g.n,g.w),positive)]
    grants=[tuple(v*scales[j] if v>0 else v for j,v in enumerate(r)) for r in req]
    flows=[];candidate=[];gn=replace(g)
    for node,tn,(dc,dw) in zip(nodes,t0,grants):
        dE=dc*hc(t if dc>=0 else tn)+dw*hv(t if dw>=0 else tn)
        flows.append(dE);candidate.append(replace(node,n=node.n+dc,w=node.w+dw,E=node.E+dE))
    # set residual gas by retained and incoming inventories, not post-hoc clipping
    # fsum minimizes reverse order rounding when consuming full donor.
    for j,key in ((0,'n'),(1,'w')):
        a=getattr(g,key);out=math.fsum(max(0.,x[j]) for x in grants);back=math.fsum(max(0.,-x[j]) for x in grants)
        if scales[j]!=1 and positive[j]>0:out=a # exact full donor allocation (roundoff only)
        setattr(gn,key,(a-out)+back)
    gn.E-=math.fsum(flows)
    # Reject an unsupported exchange atomically; no clipping or extrapolation.
    for node in candidate:node.state()
    gn.state()
    g.n,g.w,g.E=gn.n,gn.w,gn.E
    for old,new in zip(nodes,candidate):old.n,old.w,old.E=new.n,new.w,new.E
    return grants,scales

def run(g,nodes,dt,seconds,split='exchange-first',mode='simultaneous',edges=None):
    if split not in ('exchange-first','conduction-first') or mode not in ('simultaneous','forward','reverse'):raise ValueError('unsupported splitting or order')
    if not math.isfinite(dt) or dt<=0 or not math.isfinite(seconds) or seconds<0:raise ValueError('invalid time')
    if len({n.name for n in nodes})!=len(nodes):raise ValueError('distinct node names required')
    if any(n.slab and n.slab.dt!=dt for n in nodes):raise ValueError('slab step inconsistent with source timestep')
    before=inventory(g,nodes);initial_nodes=[n.snapshot() for n in nodes];initial_gas=dict(V=g.V,n=g.n,w=g.w,inert=g.inert,E=g.E,T=g.state()[0]+T0);maxerr=[0.]*4;maxinterface=0.;grants={n.name:[0.,0.,0.,0.] for n in nodes};caps=[1.,1.]
    netgross=0.;netphase=0.
    if edges is not None:
        network=load('q40_network','Q-40/network/model.py')
        brines=[n for n in nodes if n.kind=='brine']
        if any(n.slab for n in brines):raise ValueError('do not duplicate network solid storage')
    def transport():
        nonlocal netgross,netphase
        if edges is None:return
        source=[network.Node(n.w,n.s,n.n,n.E,n.V,n.cap) for n in brines]
        target,diag=network.step(source,[network.Edge(*e) for e in edges],dt)
        netgross+=diag['gross_water']
        for n,b in zip(brines,target):
            n.w,n.s,n.n,n.E=b.w,b.s,b.D,b.E
            a=network.phase(b);t,i,l=n.state()
            netphase=max(netphase,abs(a['t']-t),abs(a['ice']-i),abs(a['liquid']-l))
    steps=round(seconds/dt)
    if abs(steps*dt-seconds)>1e-9:raise ValueError('steps')
    for _ in range(steps):
        if split=='conduction-first':
            transport()
            for node in nodes:maxinterface=max(maxinterface,node.conduct())
        if mode=='simultaneous':
            batch=[nodes]
        else:batch=[[n] for n in (nodes if mode=='forward' else nodes[::-1])]
        for b in batch:
            x,sc=exchange(g,b,dt);caps=[min(a,y) for a,y in zip(caps,sc)]
            for n,(c,w) in zip(b,x):
                for j,v in enumerate((max(c,0),max(-c,0),max(w,0),max(-w,0))):grants[n.name][j]+=v
        if split=='exchange-first':
            transport()
            for node in nodes:maxinterface=max(maxinterface,node.conduct())
        cur=inventory(g,nodes);maxerr=[max(a,abs(b-c)) for a,b,c in zip(maxerr,before,cur)]
    t,pC,pW=g.state();return dict(initial_inventory=before,initial_nodes=initial_nodes,initial_gas=initial_gas,final_inventory=inventory(g,nodes),max_inventory_residual=maxerr,max_interface_J=maxinterface,minimum_grant_scale=caps,transfers=grants,gas=dict(T=t+T0,pC=pC,pW=pW,n=g.n,w=g.w,inert=g.inert,E=g.E),nodes=[n.snapshot() for n in nodes],steps=steps,network_gross_water=netgross,max_network_phase_diff=netphase)
