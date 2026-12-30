"""Closed finite pore/atmosphere compartments; research-only. SI, common Q34/Q40 reference."""
from dataclasses import dataclass,replace
import math,sys,importlib.util
from pathlib import Path
from scipy.optimize import brentq
BASE=Path(__file__).resolve().parents[2]
def load(name,path):
    p=importlib.util.spec_from_file_location(name,BASE/path);m=importlib.util.module_from_spec(p);sys.modules[name]=m;p.loader.exec_module(m);return m
q40=load('q42_q40','Q-40/coupling/model.py');q34=q40.q34
net=load('q42_net','Q-40/network/model.py')
hyd=load('q42_hyd','Q-42/hydraulic/model.py')
R=q40.R; T0=q40.T0; RV=q40.RV; MW=R/RV; CV=q34.CV; CVW=q40.CVW; UV0=q40.UV0; HSOL=q40.HSOL
CW,CI,CS,LF=q34.phase.C_W,q34.phase.C_I,q34.phase.C_S,q34.phase.L

@dataclass(frozen=True)
class Pocket:
    name:str;V:float;C:float;w:float;s:float;D:float;c:float;i:float;v:float;E:float;Pc:float=0.;kw:float=0.;kc:float=0.;aw:float=.95;cold:float=1.
    def phase(self,t):
        if self.w==0:return 0.,0.,0.,0.
        ice,cond=q34.mix(self.w,self.s,t,True);liq=self.w-ice
        return ice,liq,cond,liq/1000+self.s/2160
    def energy(self,t):
        ice,liq,cond,lv=self.phase(t)
        thermal=q34.phase.enthalpy(self.w,self.s,ice,t,self.C)+self.D*(CV*t+HSOL)
        gas=(CV*(self.c+self.i)+CVW*self.v)*t+UV0*self.v
        surface=-self.Pc*lv
        return thermal,gas,surface
    def state(self):
        if not all(math.isfinite(x) for x in vars(self).values() if not isinstance(x,str)) or min(self.C,self.w,self.s,self.D,self.c,self.i,self.v,self.Pc,self.kw,self.kc)<0 or not self.V>0 or not 0<self.aw<=1 or not self.cold>0:raise ValueError('inventory or parameter')
        if self.w==0 and (self.s or self.D):raise ValueError('dry salt/carbon outside model')
        if self.w>0 and self.s==0:raise ValueError('pure water plateau not implemented')
        if self.C+CV*(self.c+self.i)+CVW*self.v+CW*self.w<=0:raise ValueError('zero thermal capacitance')
        t=brentq(lambda t:sum(self.energy(t))-self.E,-15.,10.,xtol=1.e-12)
        ice,liq,cond,lv=self.phase(t);Vg=self.V-cond
        if Vg<.01*self.V or self.w/917+self.s/2160>.99*self.V:raise ValueError('no reserved gas volume')
        if self.s and (liq<=0 or self.s/liq/q34.MW>3.+1.e-10):raise ValueError('unsupported brine concentration')
        T=t+T0;pc=self.c*R*T/Vg;pi=self.i*R*T/Vg;pv=self.v*RV*T/Vg;p=pc+pi+pv
        if self.w and p-self.Pc<0:raise ValueError('negative liquid absolute pressure unsupported')
        th,gas,surface=self.energy(t)
        return dict(t=t,T=T,ice=ice,liquid=liq,cond=cond,liquid_volume=lv,Vg=Vg,pc=pc,pi=pi,pv=pv,p=p,pl=p-self.Pc,thermal=th,gas_U=gas,surface_U=surface,Echeck=th+gas+surface)
    def snapshot(self):return {**vars(self),**self.state()}

def make(name,V,C,w,s,D,T,pC,pI,pV,Pc=0.,kw=0.,kc=0.,aw=.95,cold=1.):
    t=T-T0;n=Pocket(name,V,C,w,s,D,0.,0.,0.,0.,Pc,kw,kc,aw,cold);Vg=V-n.phase(t)[2]
    n=replace(n,c=pC*Vg/(R*T),i=pI*Vg/(R*T),v=pV*Vg/(RV*T));n=replace(n,E=sum(n.energy(t)));n.state();return n

def total(ns):return tuple(math.fsum(x for x in a) for a in zip(*[(n.c+n.D,n.i,n.w+n.v,n.s,n.E) for n in ns]))

@dataclass(frozen=True)
class GasEdge:
    a:int;b:int;G:float;oneway:bool=False # Darcy conductance m³/(Pa s) conditional, no fitted gas permeability.

def gas_step(ns,edges,dt):
    if not math.isfinite(dt) or dt<=0:raise ValueError('gas timestep')
    ss=[n.state() for n in ns];degree=[0.]*len(ns);N=[n.c+n.i+n.v/MW for n in ns];asks=[];out=[0.]*len(ns)
    for e in edges:
        if not math.isfinite(e.G) or e.G<0 or e.a==e.b or min(e.a,e.b)<0 or max(e.a,e.b)>=len(ns):raise ValueError('gas edge')
        if e.oneway and ss[e.a]['p']<=ss[e.b]['p']:continue
        a,b=(e.a,e.b) if ss[e.a]['p']>=ss[e.b]['p'] else (e.b,e.a)
        p,q=ss[a]['p'],ss[b]['p'];co=e.G*(p+q)/(2*R*ss[a]['T']);x=dt*co*(p-q);degree[a]+=co;degree[b]+=co
        # Pressure equilibration stability guard, independent of hard stock cap:
        # isothermal pair difference cannot overshoot. For finite heat-capacity feedback this is only a local guard.
        cap=(p-q)/(R*(ss[a]['T']/ss[a]['Vg']+ss[b]['T']/ss[b]['Vg']))
        if x*1.4>cap*.5+1e-14:raise ValueError('gas pressure timestep')
        asks.append((a,b,x));out[a]+=x
    if any(dt*degree[j]*1.4*R*ss[j]['T']/ss[j]['Vg']>.5 for j in range(len(ns))):raise ValueError('gas aggregate pressure timestep')
    sc=[min(1.,n/s) if s else 1. for n,s in zip(N,out)];d=[[0.]*4 for _ in ns];moves=[]
    for a,b,x in asks:
        x*=sc[a]
        if x==0:continue
        n=ns[a];f=x/N[a];c,i,v=n.c*f,n.i*f,n.v*f;t=ss[a]['t'];E=(c+i)*q40.hc(t)+v*q40.hv(t)
        for k,z in enumerate((c,i,v,E)):d[a][k]-=z;d[b][k]+=z
        moves.append(dict(src=a,dst=b,c=c,i=i,v=v,E=E))
    result=[replace(n,c=n.c+x[0],i=n.i+x[1],v=n.v+x[2],E=n.E+x[3]) for n,x in zip(ns,d)]
    fs=[n.state() for n in result]
    # Conservative nonlinear local anti-reversal check, not an entropy proof.
    for a,b,x in asks:
        if x>0:
            tol=1e-8*max(1.,ss[a]['p'],ss[b]['p'],fs[a]['p'],fs[b]['p'])
            if fs[a]['p']-fs[b]['p'] < -tol:raise ValueError('gas pressure reversal; refine step')
    return result,moves

def gas_interval(ns,edges,dt,depth=0):
    # Retry only immutable gas sub-operator on pressure-guard rejection; never clip pressure.
    try:
        y,m=gas_step(ns,edges,dt);return y,m,1,0
    except ValueError as e:
        if 'gas pressure' not in str(e) and 'gas aggregate pressure' not in str(e):raise
        if depth>=20:raise ValueError('gas refinement exhausted') from e
        a,ma,na,ra=gas_interval(ns,edges,dt/2,depth+1)
        b,mb,nb,rb=gas_interval(a,edges,dt/2,depth+1)
        return b,ma+mb,na+nb,ra+rb+1

def phase_drives(n,a):
    if a['liquid']<=0:return None,None
    T=a['T'];t=a['t'];liq=a['liquid'];C=W=None
    if n.kc:
        m=n.s/liq/q34.MW;H=q34.diss.henry(max(T,T0),m)*(n.cold if t<0 else 1.)
        target=H*a['pc']*liq;C=target-n.D
    if n.kw:
        p=q40.ads.frost(T) if a['ice']>0 else n.aw*q40.ads.supercooled(T)
        W=p-a['pv']
    return C,W

def phase_step(ns,dt):
    if not math.isfinite(dt) or dt<=0:raise ValueError('phase timestep')
    result=[];flows=[]
    for n in ns:
        a=n.state();dc=dw=0.;t=a['t'];T=a['T'];liq=a['liquid'];c0,w0=phase_drives(n,a)
        if c0 is not None:
            dc=c0*(-math.expm1(-n.kc*dt));dc=min(n.c,max(-n.D,dc))
        if w0 is not None:
            dw=w0*a['Vg']/(RV*T)*(-math.expm1(-n.kw*dt)) # positive evaporation
            dw=min(max(0.,n.w-n.s/(3*q34.MW)),max(-n.v,dw))
            dw=max(dw,-max(0.,(.99*n.V-n.s/2160)*917-n.w))
        r=replace(n,D=n.D+dc,c=n.c-dc,w=n.w-dw,v=n.v+dw);b=r.state();c1,w1=phase_drives(r,b)
        # Cross-coupled finite thermal/phase source safeguard, not an equilibrium/entropy proof.
        if dc and c0 is not None and c1 is not None and c0*c1<0 and abs(c1)>1e-8*max(1e-12,n.D,r.D,abs(c0)):
            raise ValueError('phase driving reversal CO2; refine step')
        if dw and w0 is not None and w1 is not None and w0*w1<0 and abs(w1)>1e-8*max(1.,a['pv'],b['pv'],abs(w0)):
            raise ValueError('phase driving reversal H2O; refine step')
        result.append(r);flows.append(dict(D=dc,evap=dw))
    return result,flows

def phase_interval(ns,dt,depth=0):
    try:
        y,m=phase_step(ns,dt);return y,m,1,0
    except ValueError as e:
        if 'phase driving reversal' not in str(e):raise
        if depth>=20:raise ValueError('phase refinement exhausted') from e
        a,ma,na,ra=phase_interval(ns,dt/2,depth+1)
        b,mb,nb,rb=phase_interval(a,dt/2,depth+1)
        return b,ma+mb,na+nb,ra+rb+1

def pressure_work_piston(V0,T_initial,N,Cv,V_targets,store):
    """Independent ideal adiabatic piston oracle: implicit midpoint work integration.
    Mechanical actuator has finite energy; no gas influx or infinite thermal reservoir.
    """
    if not all(math.isfinite(x) for x in (V0,T_initial,N,Cv,store)) or min(V0,T_initial,N,Cv)<=0 or store<0:raise ValueError('piston initial state')
    V=V0;T=T_initial;E=N*Cv*T;E0=E+store;rows=[]
    for Vn in V_targets:
        if not math.isfinite(Vn) or Vn<=0:raise ValueError('volume')
        # dU=−p_mid dV, p_mid=(NRT_mid/V_mid)
        k=N*R*(Vn-V)/(V+Vn)
        Tn=(N*Cv-k)*T/(N*Cv+k);En=N*Cv*Tn;work=En-E
        if store-work<0 or Tn<=0:raise ValueError('actuator energy exhausted')
        store-=work;V=Vn;T=Tn;E=En
        rows.append(dict(V=V,T=T,p=N*R*T/V,work=work,store=store,residual=E+store-E0))
    return rows

def liquid_step(ns,tubes,dt,indices):
    ss=[n.state() for n in ns];parts=[ns[j] for j in indices];sp=[ss[j] for j in indices]
    # Q40 condensed state equivalent; gas and surface energy deliberately excluded.
    raw=[hyd.Node(n.w,n.s,n.D,a['thermal'],n.V,n.C,0.) for n,a in zip(parts,sp)]
    st=[hyd.phase(n) for n in raw];diff=max([0.]+[max(abs(a['t']-b['t']),abs(a['ice']-b['ice']),abs(a['cond']-b['v'])) for a,b in zip(sp,st)])
    if diff>1e-8:raise ValueError('phase mismatch across actual operators')
    # Conservative local frozen-composition responsiveness (not full coupled entropy/phase bound).
    degree=[0.]*len(parts);K=[0.]*len(parts)
    for e in tubes:
        G=hyd.conductance(e,raw,st);degree[e.a]+=G;degree[e.b]+=G;K[e.a]+=e.K;K[e.b]+=e.K
    if any(dt*degree[j]*(1.4*sp[j]['p']/sp[j]['Vg'])/.95**2.4>.5 or dt*K[j]/parts[j].C>.5 for j in range(len(parts))):raise ValueError('liquid aggregate pressure/heat timestep')
    moves=hyd.liquid_proposals(raw,tubes,[a['p'] for a in sp],[n.Pc for n in parts],dt,g=0.)
    d=[[0.]*4 for _ in ns];pressure_transfer=0.;driving=0.;log=[]
    for m in moves:
        a,b=indices[m['src']],indices[m['dst']];dV=m['volume_m3'];pwork=ss[a]['pl']*dV;h=m['energy_J']+pwork
        for k,x in enumerate((m['water_kg'],m['salt_kg'],m['carbon_mol'],h)):d[a][k]-=x;d[b][k]+=x
        pressure_transfer+=pwork;driving+=m['driving_work_J'];log.append({**m,'src':a,'dst':b,'pressure_enthalpy_J':pwork,'total_enthalpy_J':h})
    for e in tubes:
        a,b=indices[e.a],indices[e.b];heat=dt*e.K*(ss[a]['t']-ss[b]['t']);d[a][3]-=heat;d[b][3]+=heat
    result=[replace(n,w=n.w+x[0],s=n.s+x[1],D=n.D+x[2],E=n.E+x[3]) for n,x in zip(ns,d)];fin=[n.state() for n in result]
    # Trapezoidal gas-only p dV diagnostic: changes also reflect phase and heat exchange;
    # never re-add this internal work into total E.
    pdv=-math.fsum(.5*(a['p']+b['p'])*(b['Vg']-a['Vg']) for a,b in zip(ss,fin))
    return result,log,dict(pressure_enthalpy_J=pressure_transfer,driving_work_J=driving,internal_gas_pdv_diagnostic_J=pdv,max_phase_difference=diff)

def run(ns,tubes,gas_edges,dt,seconds,order=('liquid','gas','phase'),indices=(0,1)):
    if not math.isfinite(dt) or dt<=0 or not math.isfinite(seconds) or seconds<0 or set(order)!={'liquid','gas','phase'} or len(order)!=3 or len({n.name for n in ns})!=len(ns):raise ValueError('run configuration')
    if tubes and (len(set(indices))!=len(indices) or min(indices)<0 or max(indices)>=len(ns)):raise ValueError('liquid indices')
    count=round(seconds/dt)
    if abs(count*dt-seconds)>1e-8:raise ValueError('fractional horizon')
    before=total(ns);initial=[n.snapshot() for n in ns];err=[0.]*5;Eroot=0.;gross=gasgross=0.;phaseC=phaseW=0.;phaseDiff=0.;driving=pressureH=pdv=0.;maxRe=maxEntry=0.;gas_substeps=gas_retries=phase_substeps=phase_retries=0;gastrans=[];curves=[]
    for step in range(count):
        for op in order:
            if op=='liquid' and tubes:
                ns,m,diag=liquid_step(ns,tubes,dt,indices)
                maxRe=max([maxRe]+[x.get('Re_nominal',0.) for x in m]);maxEntry=max([maxEntry]+[x.get('entry_length_ratio',0.) for x in m]);gross+=math.fsum(x['water_kg'] for x in m);driving+=diag['driving_work_J'];pressureH+=diag['pressure_enthalpy_J'];pdv+=diag['internal_gas_pdv_diagnostic_J'];phaseDiff=max(phaseDiff,diag['max_phase_difference'])
            elif op=='gas' and gas_edges:
                ns,m,sub,retry=gas_interval(ns,gas_edges,dt);gas_substeps+=sub;gas_retries+=retry;gasgross+=math.fsum(x['c']+x['i']+x['v']/MW for x in m);gastrans.extend([dict(src=x['src'],dst=x['dst'],c=x['c'],i=x['i'],v=x['v']) for x in m])
            elif op=='phase':
                ns,m,sub,retry=phase_interval(ns,dt);phase_substeps+=sub;phase_retries+=retry;phaseC+=math.fsum(abs(x['D']) for x in m);phaseW+=math.fsum(abs(x['evap']) for x in m)
            now=total(ns);err=[max(x,abs(y-z)) for x,y,z in zip(err,now,before)]
            for n in ns:Eroot=max(Eroot,abs(n.state()['Echeck']-n.E))
        if step in {0,count//4-1,count//2-1,count-1}:curves.append(dict(seconds=(step+1)*dt,p=[n.state()['p'] for n in ns],w=[n.w for n in ns]))
    # gas-flow directional totals; compact, not sample-level source provenance
    gt={}
    for x in gastrans:
        key=f"{x['src']}->{x['dst']}";a=gt.setdefault(key,[0.,0.,0.]);a[0]+=x['c'];a[1]+=x['i'];a[2]+=x['v']
    return dict(order=order,dt=dt,seconds=seconds,initial=initial,final=[n.snapshot() for n in ns],initial_total=before,final_total=total(ns),max_total_residual=err,max_energy_root=Eroot,max_cross_phase=phaseDiff,max_Re_nominal=maxRe,max_entry_length_ratio=maxEntry,gross_liquid_kg=gross,gross_gas_mol=gasgross,gas_substeps=gas_substeps,gas_retries=gas_retries,phase_substeps=phase_substeps,phase_retries=phase_retries,phase_C_mol=phaseC,phase_water_kg=phaseW,liquid_driving_work_J=driving,liquid_pressure_enthalpy_J=pressureH,internal_pdv_diagnostic_J=pdv,gas_transfers=gt,curves=curves)
