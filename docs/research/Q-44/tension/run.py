"""Finite conditional pre-wetted pore-pair; STOP at unsupported phase/nucleus event.
Not a Mars permeability or post-cavitation model. All SI, no global rescaling.
"""
from pathlib import Path
from dataclasses import dataclass, replace, asdict
import importlib.util, sys, math, json
from scipy.integrate import solve_ivp, quad
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q42_tension_control',HERE.parents[1]/'Q-42/hydraulic/model.py')
h=importlib.util.module_from_spec(spec);sys.modules[spec.name]=h;spec.loader.exec_module(h)
GAM=1+h.R/29
K_B=1.380649e-23

@dataclass(frozen=True)
class Params:
    P0:tuple=(636.,636.)
    V:tuple=(1e-5,1e-5)
    L0:tuple=(5e-6,1e-6)
    body:tuple=(1e-4,1e-6)
    gamma:float=.075
    T:float=269.15
    Pv:float=200. # conditional activity/temperature; not evaluated field value
    rs:float=.10 # salt kg / water kg, same composition
    mu:float=.004
    rt:float=5e-6
    lt:float=.001
    N:int=10000
    heat_capacity:float=200.
    guard:str='metastable' # pre-existing fully wetted path, no new cavity claim
    nucleus_i:int=0
    nucleus_r:float=130e-6
    entry_i:int=1
    entry_r:float=2e-6
    def __post_init__(self):
        if not (all(len(v)==2 for v in (self.P0,self.V,self.L0,self.body)) and all(math.isfinite(z) and z>0 for z in (*self.P0,*self.V,*self.L0,*self.body,self.gamma,self.T,self.mu,self.rt,self.lt,self.heat_capacity,self.nucleus_r,self.entry_r)) and all(l<.98*v for l,v in zip(self.L0,self.V)) and type(self.N)==int and self.N>=0 and math.isfinite(self.Pv) and 0<=self.Pv and 0<=self.rs<=.17 and self.guard in ('metastable','q42','vapor_nucleus','gas_entry','both') and self.nucleus_i in (0,1) and self.entry_i in (0,1)):raise ValueError('unsupported parameters')
        t=self.T-273.15
        if not -15<=t<=20 or (t<0 and self.rs/(1+self.rs)<h.net.salt_wt(t)):raise ValueError('conditional all-liquid Q40 thermal domain')
    @property
    def Pc(self):return tuple(h.capillary_pressure(r,self.gamma) for r in self.body)
    @property
    def G(self):return self.N*math.pi*self.rt**4/(8*self.mu*self.lt)
    @property
    def vkg(self):return 1/h.RW+self.rs/h.RS
    @property
    def rho(self):return (1+self.rs)/self.vkg
    @property
    def lower(self):return max(-self.L0[1]*.999,self.L0[0]-.98*self.V[0])
    @property
    def upper(self):return min(self.L0[0]*.999,.98*self.V[1]-self.L0[1])

def state(p,x):
    l=(p.L0[0]-x,p.L0[1]+x)
    v=tuple(V-L for V,L in zip(p.V,l))
    v0=tuple(V-L for V,L in zip(p.V,p.L0))
    pressure=tuple(P*(u0/u)**GAM for P,u0,u in zip(p.P0,v0,v))
    gasT=tuple(p.T*(u0/u)**(GAM-1) for u0,u in zip(v0,v))
    n=tuple(P*u/(h.R*p.T) for P,u in zip(p.P0,v0))
    pl=tuple(P-c for P,c in zip(pressure,p.Pc))
    if max(map(abs,pl))>3e5:raise ValueError('conditional small-strain liquid pressure support')
    u=sum(ni*29*t for ni,t in zip(n,gasT))
    cap=-sum(c*L for c,L in zip(p.Pc,l))
    return dict(x_m3=x,liquid_m3=l,gas_void_m3=v,gas_mol=n,gas_T_K=gasT,Pgas_Pa=pressure,Pliquid_Pa=pl,gas_J=u,capillary_J=cap,mechanical_J=u+cap,water_kg=tuple(L/p.vkg for L in l),salt_kg=tuple(L/p.vkg*p.rs for L in l))

def margins(p,s):
    pl=s['Pliquid_Pa'];pg=s['Pgas_Pa']
    m={'negative_transfer_stock_or_void_bound':s['x_m3']-p.lower,'positive_transfer_stock_or_void_bound':p.upper-s['x_m3']}
    if p.guard=='q42':m['q42_unsupported_negative_P']=min(pl)
    if p.guard in ('gas_entry','both'):
        i=p.entry_i
        # Connected dry gas at same node faces a wetted circular entrance,
        # fully wetting. Threshold is NOT a gas-free vapor nucleus.
        m['connected_gas_entry']=2*p.gamma/p.entry_r-(pg[i]-pl[i])
    if p.guard in ('vapor_nucleus','both'):
        # idealized existing free spherical VAPOR nucleus, no permanent gas;
        # fixed Pv external scenario, no nucleation rate or growth law.
        m['existing_vapor_nucleus']=2*p.gamma/p.nucleus_r-(p.Pv-pl[p.nucleus_i])
    return m

def cnt(p,pl):
    d=p.Pv-pl
    if d<=0:return None
    r=2*p.gamma/d; B=16*math.pi*p.gamma**3/(3*d*d)
    return dict(critical_radius_m=r,barrier_J=B,barrier_kBT=B/(K_B*p.T))

def run(p,tmax=3600.,max_step=15.):
    s0=state(p,0)
    def rhs(t,y):
        s=state(p,float(y[0])); dp=s['Pliquid_Pa'][0]-s['Pliquid_Pa'][1]
        Q=p.G*dp
        Re=2*p.rt*p.rho*abs(Q)/(p.N*math.pi*p.rt**2*p.mu) if p.N else 0
        if Re>2000 or .05*Re*2*p.rt>p.lt:raise ValueError('laminar entrance limit')
        return [Q,dp*Q] # dissipative heat integrated separately, independent work
    m0=margins(p,s0);failure=[k for k,v in m0.items() if v<=0]
    if failure:
        times=[0.];sol=[[0.],[0.]];reason=failure
    else:
        def make_event(k):
            def event(t,y):return margins(p,state(p,float(y[0])))[k]
            event.terminal=True;event.direction=-1
            return event
        keys=list(m0)
        a=solve_ivp(rhs,[0,tmax],[0.,0.],rtol=2e-10,atol=[1e-16,1e-11],
                    max_step=max_step,events=[make_event(k) for k in keys])
        if not a.success:raise RuntimeError(a.message)
        times=a.t;sol=a.y;reason=[k for k,v in zip(keys,a.t_events) if len(v)]
    s=state(p,float(sol[0][-1]));heat=float(sol[1][-1])
    residual=abs(s['mechanical_J']+heat-s0['mechanical_J'])
    m=margins(p,s)
    # Independent quadrature over transported volume, not time.
    oracle=quad(lambda x:state(p,x)['Pliquid_Pa'][0]-state(p,x)['Pliquid_Pa'][1],0,s['x_m3'],epsabs=1e-14)[0]
    return dict(params=asdict(p),initial=s0,terminal=s,stop_s=float(times[-1]),stop=reason or ['duration'],guard_initial=m0,guard_terminal=m,heat_J=heat,heat_oracle_J=oracle,combined_energy_residual_J=residual,thermal_delta_K=heat/p.heat_capacity,water_mass_residual_kg=abs(sum(s['water_kg'])-sum(s0['water_kg'])),salt_mass_residual_kg=abs(sum(s['salt_kg'])-sum(s0['salt_kg'])),initial_CNT=[cnt(p,v) for v in s0['Pliquid_Pa']])

def q42_positive(dt):
    # Q42 actual step vs same scalar branch; warm pure water, no phase change.
    p=Params(P0=(14000,10000),body=(.001,.001),rs=0,T=275.15,N=1000)
    n=[h.make(L*h.RW,0,0,p.T-273.15,V,100) for L,V in zip(p.L0,p.V)]
    gas=[h.Gas(P*(V-L)/(h.R*p.T),p.T) for P,V,L in zip(p.P0,p.V,p.L0)]
    tube=h.Tube(0,1,p.rt,p.lt,p.mu,count=p.N)
    for i in range(round(300/dt)):n,gas,_=h.step(n,[tube],gas,p.Pc,dt,freeze=False)
    reference=run(p,tmax=300)
    return dict(dt=dt,actual_q42_x_m3=(n[1].w-p.L0[1]*h.RW)/h.RW,oracle_x_m3=reference['terminal']['x_m3'])

def main():
    p=Params()
    cases={k:run(replace(p,guard=k)) for k in ('metastable','q42','vapor_nucleus','gas_entry','both')}
    cases.update(zero=run(replace(p,body=(1e-6,1e-6))),cut=run(replace(p,N=0)),same_pg_high=run(replace(p,P0=(160000.,160000.))),mirror=run(replace(p,P0=p.P0[::-1],V=p.V[::-1],L0=p.L0[::-1],body=p.body[::-1])),small_nucleus=run(replace(p,guard='vapor_nucleus',nucleus_r=1e-6)),small_entry=run(replace(p,guard='gas_entry',entry_r=.5e-6)))
    # Sensitivity: geometric entry and pre-existing vapor, no inferred distribution.
    sweep=[]
    for r in (0.25e-6,.5e-6,1e-6,2e-6,10e-6,100e-6,300e-6):
        for kind in ('gas_entry','vapor_nucleus'):
            for pv in (20.,200.,600.):
                x=run(replace(p,guard=kind,entry_r=r,nucleus_i=1,nucleus_r=r,Pv=pv))
                sweep.append(dict(radius_m=r,kind=kind,Pv_Pa=pv,stop=x['stop'],stop_s=x['stop_s'],x_m3=x['terminal']['x_m3']))
    pos=[q42_positive(d) for d in (30,15,7.5,3.75)]
    boundaries={k:dict(P_air_Pa=P,zero_radius_m=2*p.gamma/P,Pl_by_curvature_Pa={str(r):P-2*p.gamma/r for r in (1e-6,10e-6,100e-6,1e-3)}) for k,P in [('genesis',636.),('IX_global',11606.2),('IX_Valles',15651.7),('IX_Hellas',18131.3),('IX_Olympus',2889.1)]}
    out=dict(cases=cases,sweep=sweep,q42_positive=pos,conditional_equal_air_pressure_diagnostics=boundaries,reference_ambient_r_to_zero_m=2*p.gamma/636.,experimental_controls={'Herbert_2006_water_T_C':[0,80],'Herbert_2006_pressure_Pa':[-26e6,-17e6],'Azouzi_2013_quartz_water_pressure_order_Pa':-140e6})
    (HERE/'results.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    for k,v in cases.items():print(k,v['stop'],v['stop_s'],v['terminal']['x_m3'],v['heat_J'],v['combined_energy_residual_J'])
    print(pos)

if __name__=='__main__':main()
