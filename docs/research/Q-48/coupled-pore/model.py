"""Finite two/graph condensed NaCl reservoirs with Q42 gas work and tube mobility.
Conditional cold equilibrium / pressure-positive branch, no Henry, vapor, kinetics or geography."""
from pathlib import Path
from dataclasses import dataclass, replace, asdict
import importlib.util,sys,math
from scipy.optimize import brentq
BASE=Path(__file__).resolve().parents[2]
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,BASE/p)
    x=importlib.util.module_from_spec(spec);sys.modules[name]=x;spec.loader.exec_module(x);return x
cold=load('q48_cold','Q-46/cold-salt/model.py')
hyd=load('q48_q42','Q-42/hydraulic/model.py')
Gas,Tube,R=hyd.Gas,hyd.Tube,hyd.R
RW,RI,RS,CW,CS=hyd.RW,hyd.RI,hyd.RS,hyd.CW,hyd.CS
@dataclass(frozen=True)
class Pore:
    W:float;S:float;E:float;V:float;C:float;Pc:float=0.;rho_hh:float=1610.;Hs:float=0.;Hh:float=-1800.;Cph:float=130.
    def stem(self):return cold.Stand(self.W,self.S,self.C,self.Hs,self.Hh,self.Cph)
    def state(self):
        if not all(math.isfinite(x) for x in vars(self).values()) or min(self.W,self.S,self.Pc)<0 or min(self.C,self.V,self.rho_hh)<=0 or not 1590<=self.rho_hh<=1654:raise ValueError('pore parameters')
        p=self.stem().solve(self.E)
        # Liquid volume Q42 additive proxy, NOT measured cold/high-salinity density.
        lv=p['liquid_water']/RW+p['dissolved_salt']/RS
        iv=p['ice']/RI;hv=(p['hh_salt']+p['hh_water'])/self.rho_hh;sv=p['halite']/RS
        v=lv+iv+hv+sv
        if self.V-v<.02*self.V-1e-14:raise ValueError('gas void reserve')
        return dict(**p,liquid_volume=lv,ice_volume=iv,hydrate_volume=hv,halite_volume=sv,v=v,void=self.V-v)
def make(W,S,T,V=.005,C=10000.,Pc=0.,rho_hh=1610.,**kw):
    n=Pore(W,S,0.,V,C,Pc,rho_hh,**kw);s=n.stem();n=replace(n,E=s.energy(T,s.phase(T)));n.state();return n
def gas_at(n,p,T_K,mode):
    if mode=='sealed':return Gas(p*n.state()['void']/(R*T_K),T_K)
    if mode=='vented':return Gas(0.,T_K,ambient_Pa=p)
    raise ValueError('mode')
def pressure(ns,ga,st=None):
    st=st or [n.state() for n in ns];return [g.pressure(s['void']) for g,s in zip(ga,st)]
def mech(ns,ga,st=None):
    st=st or [n.state() for n in ns];return math.fsum([*(g.U() for g in ga),*(-n.Pc*s['liquid_volume'] for n,s in zip(ns,st))])
def totals(ns,ga):
    return {'water_kg':math.fsum(n.W for n in ns),'salt_kg':math.fsum(n.S for n in ns),'E_condensed_J':math.fsum(n.E for n in ns),'mechanical_J':mech(ns,ga),'combined_J':math.fsum(n.E for n in ns)+mech(ns,ga)}
def aperture_state(s,closure):
    # Reuse actual Q42 area law; express selected solid volume as equivalent ice mass.
    vol=s['ice_volume']+(s['hydrate_volume']+s['halite_volume'] if closure=='all_solid' else 0.)
    return {'ice':vol*RI}
def conductance(e,ns,st,closure):
    if closure not in ('ice_only','all_solid'):raise ValueError('closure')
    return hyd.conductance(e,ns,[aperture_state(s,closure) for s in st])
def proposals(ns,tubes,pressures,st,dt,closure='all_solid'):
    # Adapted Q42 paired liquid proposal algebra: actual conductance; explicit
    # dissolved salt vs hydrate/halite; no Q42 Node phase/3m Henry cap.
    if not math.isfinite(dt) or dt<=0 or len(ns)!=len(pressures):raise ValueError('timestep')
    pl=[p-n.Pc for p,n in zip(pressures,ns)]
    if not all(math.isfinite(p) and p>=0 for p in pl):raise ValueError('negative liquid absolute pressure unsupported')
    out=[0.]*len(ns);inc=[0.]*len(ns);ask=[]
    for e in tubes:
        if max(e.a,e.b)>=len(ns):raise ValueError('tube endpoint')
        a,b=e.a,e.b
        src,dst=(a,b) if pl[a]>=pl[b] else (b,a)
        delta=abs(pl[a]-pl[b]);s=st[src];n=ns[src]
        G=conductance(e,ns,st,closure)
        if s['liquid_water']<=0:delta=0.
        rs=s['dissolved_salt']/s['liquid_water'] if s['liquid_water']>0 else 0.
        vkg=1/RW+rs/RS;rho=(1+rs)/vkg
        # Reserve conservative ice+anhydrous salt volume for inbound material, and cap 5% current gas volume.
        reservekg=1/RI+rs/RS
        dw=dt*G*delta/vkg
        openness=min(max(0.,1-aperture_state(st[i],closure)['ice']/RI/(ns[i].V*e.vulnerable)) for i in (a,b))
        rr=e.r*math.sqrt(openness);u=G*delta/(e.count*math.pi*rr*rr) if G>0 else 0.
        Re=2*rr*rho*u/e.mu;entrance=.05*Re*2*rr/e.L
        if Re>2000 or entrance>1:raise ValueError('Poiseuille laminar/entrance support')
        out[src]+=dw;inc[dst]+=dw*reservekg
        ask.append((src,dst,delta,G,dw,vkg,rs,Re,entrance))
    scaleout=[min(1.,s['liquid_water']/x) if x>0 else 1. for x,s in zip(out,st)]
    scalein=[min(1.,max(0.,min((.98*n.V-n.W/RI-n.S/RS),.05*s['void']))/x) if x>0 else 1. for x,n,s in zip(inc,ns,st)]
    result=[]
    for a,b,dp,G,dw,vkg,rs,Re,ent in ask:
        dw*=min(scaleout[a],scalein[b]);ds=dw*rs;vol=dw*vkg
        result.append(dict(src=a,dst=b,water_kg=dw,salt_kg=ds,volume_m3=vol,G=G,driving_Pa=dp,driving_work_J=dp*vol,thermal_energy_J=(CW*dw+CS*ds)*st[a]['t'],Re_nominal=Re,entry_ratio=ent))
    return result
def step(ns,tubes,ga,dt,closure='all_solid'):
    if not math.isfinite(dt) or dt<=0 or len(ga)!=len(ns) or not ns:raise ValueError('step inputs')
    st=[n.state() for n in ns];pp=pressure(ns,ga,st)
    degree=[0.]*len(ns);kdeg=[0.]*len(ns)
    for e in tubes:
        if max(e.a,e.b)>=len(ns):raise ValueError('edge')
        G=conductance(e,ns,st,closure);degree[e.a]+=G;degree[e.b]+=G;kdeg[e.a]+=e.K;kdeg[e.b]+=e.K
    for i,g in enumerate(ga):
        if g.ambient_Pa is None:
            gamma=1+R/g.Cv
            if dt*degree[i]*gamma*pp[i]/st[i]['void']/(.95**(gamma+1))>.5:raise ValueError('hydraulic timestep too large')
        if dt*kdeg[i]/ns[i].C>.5:raise ValueError('thermal timestep too large')
    mv=proposals(ns,tubes,pp,st,dt,closure)
    d=[[0.]*4 for _ in ns];weights=[0.]*len(ns)
    for m in mv:
        a,b=m['src'],m['dst']
        for j,k in enumerate(('water_kg','salt_kg','thermal_energy_J','volume_m3')):
            d[a][j]-=m[k];d[b][j]+=m[k]
        weights[a]+=m['driving_work_J']*.5;weights[b]+=m['driving_work_J']*.5
    for e in tubes:
        heat=dt*e.K*(st[e.a]['t']-st[e.b]['t'])
        d[e.a][2]-=heat;d[e.b][2]+=heat
    def clean(x):
        if x < 0:raise ValueError('negative stock: refine or terminate at dry guard')
        return x
    raw=[replace(n,W=clean(n.W+x[0]),S=clean(n.S+x[1]),E=n.E+x[2]) for n,x in zip(ns,d)]
    def local_pot(i,v,l):
        n,g,s=ns[i],ga[i],st[i]
        gn=g.update(s['void'],n.V-v)
        vent=0. if g.ambient_Pa is None else g.ambient_Pa*(v-s['v'])
        return gn.U()-g.U()-n.Pc*(l-s['liquid_volume'])+vent,gn,vent
    # frozen phase mechanical change after paired advection only; conductive heat does not move volume yet.
    dM=[local_pot(i,s['v']+x[3],s['liquid_volume']+x[3])[0] for i,(s,x) in enumerate(zip(st,d))]
    diss=-math.fsum(dM)
    if diss < -1e-9:raise ValueError('negative mechanical dissipation')
    diss=max(0.,diss);ws=math.fsum(weights)
    if not ws and diss>1e-8:raise ValueError('spurious dissipation')
    result=[];gnew=[];vents=[];phasework=[]
    for i,n in enumerate(raw):
        target=n.E+(diss*weights[i]/ws if ws else 0.)
        # Q46 E inverse includes isothermal latent plateau; impose same mechanical
        # correction loop as Q42 but exact phase volume, no fake mass/energy gauge.
        stnd=n.stem();emin=stnd.energy(-35.,stnd.solid());emax=stnd.energy(0.,stnd.high(0.))
        def evaluate(E):
            x=replace(n,E=E);s=x.state()
            pot,g,vent=local_pot(i,s['v'],s['liquid_volume'])
            return E+pot-dM[i]-target,x,g,vent,pot-dM[i]
        def f(E):return evaluate(E)[0]
        if f(emin)>1e-8 or f(emax)<-1e-8:raise ValueError('phase-mechanical energy outside cold bracket')
        # endpoint floating tolerance, otherwise bracketed solve.
        E=emin if f(emin)>0 else emax if f(emax)<0 else brentq(f,emin,emax,xtol=1e-9)
        err,x,g,vent,pw=evaluate(E)
        if abs(err)>1e-7:raise ValueError('phase-mechanical residual')
        result.append(x);gnew.append(g);vents.append(vent);phasework.append(pw)
    ps=[n.state() for n in result];p1=pressure(result,gnew,ps)
    if min(p-n.Pc for p,n in zip(p1,result))<0:raise ValueError('poststep negative liquid absolute pressure')
    return result,gnew,dict(moves=mv,dissipated_J=diss,vent_work_J=math.fsum(vents),phase_work_J=math.fsum(phasework),P_before=pp,P_after=p1)
