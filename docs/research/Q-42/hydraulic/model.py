"""Finite pressure-driven liquid network; research only. Units SI.
Condensed state/phase and thermochemical references from Q40. Gas and pore-body
capillary pressure are distinct from conducting throat geometry. No Mars fit.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import sys, importlib.util, math
spec=importlib.util.spec_from_file_location('q40_hydraulic_network',Path(__file__).resolve().parents[2]/'Q-40/network/model.py')
net=importlib.util.module_from_spec(spec);sys.modules[spec.name]=net;spec.loader.exec_module(net)
Node,phase,make=net.Node,net.phase,net.make
RW,RI,RS,CW,CI,CS,CD,HD=net.RW,net.RI,net.RS,net.CW,net.CI,net.CS,net.CD,net.HD
R=8.31446261815324
@dataclass(frozen=True)
class Tube:
    a:int;b:int;r:float;L:float;mu:float;vulnerable:float=.1;count:int=1;K:float=0.
    def __post_init__(self):
        if self.a==self.b or min(self.a,self.b)<0 or not all(math.isfinite(x) for x in (self.r,self.L,self.mu,self.vulnerable,self.K)) or min(self.r,self.L,self.mu,self.vulnerable)<=0 or self.K<0 or type(self.count)!=int or self.count<0:raise ValueError('tube geometry')
@dataclass(frozen=True)
class Gas:
    # sealed ideal single dry-gas packet; or vented bath with prescribed pressure and work.
    n:float;T:float;Cv:float=29.;ambient_Pa:float|None=None
    def __post_init__(self):
        if not all(math.isfinite(x) for x in (self.n,self.T,self.Cv)) or self.n<0 or self.T<=0 or self.Cv<=0 or (self.ambient_Pa is None and self.n<=0) or (self.ambient_Pa is not None and (not math.isfinite(self.ambient_Pa) or self.ambient_Pa<0)):raise ValueError('gas state')
    def pressure(self,v):return self.n*R*self.T/v if self.ambient_Pa is None else self.ambient_Pa
    def U(self):return self.n*self.Cv*self.T if self.ambient_Pa is None else 0.
    def update(self,old_void,new_void):
        if min(old_void,new_void)<=0:raise ValueError('gas void')
        return replace(self,T=self.T*(old_void/new_void)**(R/self.Cv)) if self.ambient_Pa is None else self

def capillary_pressure(r,gamma=.075,cos_theta=1.):
    if not all(math.isfinite(x) for x in (r,gamma,cos_theta)) or r<=0 or gamma<0 or not -1<=cos_theta<=1:raise ValueError('capillary parameter')
    return 2*gamma*cos_theta/r

def conductance(tube,nodes,phase_states):
    def open_area(i):return max(0.,1-phase_states[i]['ice']/RI/(nodes[i].V*tube.vulnerable))
    a=min(open_area(tube.a),open_area(tube.b))
    return tube.count*math.pi*tube.r**4/(8*tube.mu*tube.L)*a*a

def liquid_proposals(nodes,tubes,pressures,suctions,dt,g=3.71,freeze=True,reserve=.02,max_void_fraction=.05):
    """Pa-driven mass/solute/energy flux proposals; source snapshot and receiver caps.
    `suctions` is pressure derivative of fixed pore-body wetting energy. Each
    proposal is accepted volume and paired mass/E only; gas and mechanical work
    are booked by caller. Gas pressures must be external actual values in Pa.
    """
    N=len(nodes)
    if not math.isfinite(dt) or dt<=0 or not math.isfinite(g) or not 0<reserve<1 or not 0<max_void_fraction<=1 or len(pressures)!=N or len(suctions)!=N or any(not math.isfinite(x) or x<0 for x in pressures) or any(not math.isfinite(x) for x in suctions):raise ValueError('fluid inputs')
    if not nodes or any(not all(math.isfinite(x) for x in (n.w,n.s,n.D,n.E,n.V,n.C,n.z)) or min(n.w,n.s,n.D)<0 or min(n.V,n.C)<=0 for n in nodes):raise ValueError('pore state')
    if any(max(e.a,e.b)>=N for e in tubes):raise ValueError('tube endpoint')
    ss=[phase(n,freeze) for n in nodes];out=[0.]*N;inc=[0.]*N;data=[]
    rs=[n.s/a['liquid'] if a['liquid']>1e-15 else 0. for n,a in zip(nodes,ss)]
    rc=[n.D/a['liquid'] if a['liquid']>1e-15 else 0. for n,a in zip(nodes,ss)]
    rho=[(1+x)/(1/RW+x/RS) for x in rs]
    pl=[p-c for p,c in zip(pressures,suctions)]
    if min(pl)<0:raise ValueError('negative absolute liquid pressure; tension unsupported')
    for e in tubes:
        a,b=e.a,e.b;G=conductance(e,nodes,ss)
        # Upstream density consistent with transported mass/solution volume; reject
        # ambiguous countercurrent sign, not an invented mixed buoyancy law.
        dpab=pl[a]-pl[b]+rho[a]*g*(nodes[a].z-nodes[b].z)
        dpba=pl[b]-pl[a]+rho[b]*g*(nodes[b].z-nodes[a].z)
        if G>0 and dpab>0 and dpba>0 and ss[a]['liquid']>0 and ss[b]['liquid']>0:raise ValueError('ambiguous two-density buoyancy')
        src,dst,dp=(a,b,dpab) if dpab>0 and ss[a]['liquid']>0 else (b,a,dpba) if dpba>0 and ss[b]['liquid']>0 else (a,b,0.)
        vkg=1/RW+rs[src]/RS;reservekg=1/RI+rs[src]/RS
        dw=dt*G*dp/vkg if G>0 else 0.
        # Laminar fully developed Newtonian tube closure: check nominal, not capacity-clipped, flow.
        area_ratio=min(max(0.,1-ss[i]['ice']/RI/(nodes[i].V*e.vulnerable)) for i in (a,b))
        rr=e.r*math.sqrt(area_ratio)
        speed=G*dp/(e.count*math.pi*rr*rr) if G>0 else 0.
        Re=2*rr*rho[src]*speed/e.mu
        entry=.05*Re*2*rr/e.L
        if Re>2000 or entry>1:raise ValueError('Poiseuille laminar/entrance support')
        h=(CW+CS*rs[src]+CD*rc[src])*ss[src]['t']+HD*rc[src]
        out[src]+=dw;inc[dst]+=dw*reservekg
        data.append((src,dst,dp,G,dw,vkg,reservekg,h,Re,entry))
    dout=[min(1.,a['liquid']/x) if x else 1. for x,a in zip(out,ss)]
    din=[min(1.,max(0.,min((1-reserve)*n.V-n.w/RI-n.s/RS,max_void_fraction*a['void']))/x) if x else 1. for x,n,a in zip(inc,nodes,ss)]
    result=[]
    for src,dst,dp,G,dw,vkg,reservekg,h,Re,entry in data:
        dw*=min(dout[src],din[dst]);vol=dw*vkg
        result.append(dict(src=src,dst=dst,driving_Pa=dp,G=G,volume_m3=vol,water_kg=dw,salt_kg=rs[src]*dw,carbon_mol=rc[src]*dw,energy_J=h*dw,driving_work_J=dp*vol,Re_nominal=Re,entry_length_ratio=entry))
    return result

def pressure_state(nodes,gases,freeze=True):
    ss=[phase(n,freeze) for n in nodes]
    return [ga.pressure(a['void']) for ga,a in zip(gases,ss)]

def mechanical_energy(nodes,gases,suctions,g=3.71,freeze=True):
    ss=[phase(n,freeze) for n in nodes]
    return dict(gas_J=math.fsum(ga.U() for ga in gases),cap_J=-math.fsum(c*a['liquid_volume'] for c,a in zip(suctions,ss)),gravitational_J=math.fsum(g*n.z*(n.w+n.s) for n in nodes))

def step(nodes,tubes,gases,suctions,dt,g=3.71,freeze=True):
    """Closed adiabatic gas packets or explicit vented pressure boundary work.
    Split advection (frozen phase volume), exact reversible gas work, capillary
    fixed-area energy and gravitational energy, then local phase-volume work.
    No guessed heat source: all decrease of mechanical energy goes to heat.
    """
    N=len(nodes)
    if len(gases)!=N or len(suctions)!=N:raise ValueError('shape')
    ss=[phase(n,freeze) for n in nodes];P=pressure_state(nodes,gases,freeze)
    degree=[0.]*N;kdeg=[0.]*N
    for e in tubes:
        G=conductance(e,nodes,ss);degree[e.a]+=G;degree[e.b]+=G;kdeg[e.a]+=e.K;kdeg[e.b]+=e.K
    # For frozen-composition adiabatic gas derivative <= current gamma P/Vg
    # with 5% volume margin (factor 1.2 bounds typical gamma<2). For arbitrary Cv
    # use exact worst derivative scaling over 5% receiver-volume increment.
    for i,ga in enumerate(gases):
        if ga.ambient_Pa is None:
            gam=1+R/ga.Cv;worst=gam*P[i]/ss[i]['void']/(.95**(gam+1))
            if dt*degree[i]*worst>.5:raise ValueError('hydraulic timestep too large')
        if dt*kdeg[i]/nodes[i].C>.5:raise ValueError('thermal timestep too large')
    moves=liquid_proposals(nodes,tubes,P,suctions,dt,g,freeze)
    d=[[0.]*5 for _ in nodes];weights=[0.]*N
    for a in moves:
        src,dst=a['src'],a['dst'];vals=[a[k] for k in ('water_kg','salt_kg','carbon_mol','energy_J','volume_m3')]
        for j,y in enumerate(vals):d[src][j]-=y;d[dst][j]+=y
        weights[src]+=a['driving_work_J']*.5;weights[dst]+=a['driving_work_J']*.5
    for e in tubes:
        Q=dt*e.K*(ss[e.a]['t']-ss[e.b]['t']);d[e.a][3]-=Q;d[e.b][3]+=Q
    def floor_roundoff(x):
        if x<-1e-12:raise AssertionError('significant negative inventory')
        return max(0.,x)
    raw=[replace(n,w=floor_roundoff(n.w+x[0]),s=floor_roundoff(n.s+x[1]),D=floor_roundoff(n.D+x[2]),E=n.E+x[3]) for n,x in zip(nodes,d)]
    vold=[a['v'] for a in ss];vstar=[v+x[4] for v,x in zip(vold,d)]
    lold=[a['liquid_volume'] for a in ss];lstar=[v+x[4] for v,x in zip(lold,d)]
    def local_pot(i,v,l):
        ga=gases[i];n=nodes[i];new=ga.update(n.V-vold[i],n.V-v)
        vent=0. if ga.ambient_Pa is None else ga.ambient_Pa*(v-vold[i])
        return new.U()-ga.U()-suctions[i]*(l-lold[i])+vent,new,vent
    delta_grav=math.fsum(g*n.z*(a.w+a.s-n.w-n.s) for n,a in zip(nodes,raw))
    deltas=[local_pot(i,v,lstar[i])[0] for i,v in enumerate(vstar)]
    diss=-math.fsum([delta_grav,*deltas])
    if diss < -1e-9:raise ValueError('mechanical dissipation negative; refine step')
    diss=max(0.,diss);ws=math.fsum(weights)
    if not ws and diss>1e-8:raise AssertionError('spurious dissipation')
    heat=[diss*x/ws if ws else 0. for x in weights]
    result=[];gasnew=[];vents=[];phasework=[]
    for i,n in enumerate(raw):
        target=n.E+heat[i];x=replace(n,E=target)
        for _ in range(80):
            ph=phase(x,freeze);v=ph['v'];delta,ga,vent=local_pot(i,v,ph['liquid_volume']);corr=delta-deltas[i]
            err=x.E+corr-target
            if abs(err)<1e-9:break
            x=replace(n,E=target-corr)
        else:raise ValueError('phase-mechanical iteration; refine')
        if phase(x,freeze)['void']<.02*x.V-1e-11:raise ValueError('gas reserve')
        result.append(x);gasnew.append(ga);vents.append(vent);phasework.append(corr)
    return result,gasnew,dict(moves=moves,dissipated_J=diss,vent_work_J=math.fsum(vents),phase_work_J=math.fsum(phasework),pressure_before_Pa=P,pressure_after_Pa=pressure_state(result,gasnew,freeze))

def totals(nodes,gases,suctions,g=3.71,freeze=True):
    t=net.totals(nodes);m=mechanical_energy(nodes,gases,suctions,g,freeze);return {**t,**m,'combined_J':math.fsum((t['E'],*m.values()))}
