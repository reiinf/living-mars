"""Finite local vapor equilibrium + real Q48 hydraulic step. Sealed only."""
from dataclasses import dataclass,replace
from pathlib import Path
import math,sys,importlib.util
from scipy.optimize import brentq
P=Path(__file__).resolve().parents[2]/'Q-48/coupled-pore/model.py'
spec=importlib.util.spec_from_file_location('q50_q48',P);q=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q;spec.loader.exec_module(q)
R=q.R; MW=.01801528; MS=q.cold.MW; T0=273.15
# Akinfiev et al. Tables I/II: Aphi,beta0,beta1,C (unscaled).
ROWS={0:(.3764,.04957,.2465,.002567),-5:(.3737,.04164,.2366,.003135),-10:(.3709,.03218,.2240,.003825)}
LV0=2.5008e6  # Murphy & Koop latent vaporization at triple point (J/kg), rounded
CVV=3*R  # ideal nonlinear rigid H2O molecule, J/mol/K
U0=LV0*MW-R*T0
def activity(t,m):
    if not math.isfinite(t) or not math.isfinite(m) or not -10<=t<=0 or not 0<=m<=3:raise ValueError('moderate activity support [-10,0] C, [0,3] mol/kg')
    a,b=(-10,-5) if t<-5 else (-5,0)
    z=(t-a)/(b-a);A,B0,B1,C=(x+(y-x)*z for x,y in zip(ROWS[a],ROWS[b]))
    s=math.sqrt(m)
    phi=1-A*s/(1+1.2*s)+m*(B0+B1*math.exp(-2*s))+2*C*m*m
    return math.exp(-2*m*phi/55.50837)
def p_ice(T):
    if not 238.15<=T<=273.15:raise ValueError('ice pressure domain')
    return math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T)
def p_liq(T):
    if not 263.15<=T<=273.15:raise ValueError('solution pressure domain')
    return math.exp(54.842763-6763.22/T-4.210*math.log(T)+.000367*T+math.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*math.log(T)+.014025*T))
def target(s):
    t=s['t'];T=t+T0
    if s['liquid_water']>0:
        m=s['dissolved_salt']/s['liquid_water']/MS
        aw=activity(t,m)  # strict guard even if ice coexists
        if s['ice']>0:return p_ice(T),'ice+liquid',m
        return aw*p_liq(T),'liquid',m
    if s['ice']>0 and s['hh_salt']==0:return p_ice(T),'ice',None
    if s['ice']>0 and s['hh_salt']>0:raise ValueError('hydrate-vapor coexistence not modeled')
    if s['hh_water']>0 or s['halite']>0:raise ValueError('dry salt/hydrate vapor activity unsupported')
    return None,'dry',None
@dataclass(frozen=True)
class Mix:
    inert:float; vapor:float; T:float; Cvi:float=29.
    ambient_Pa=None
    def __post_init__(self):
        if not all(math.isfinite(x) for x in vars(self).values()) or min(self.inert,self.vapor)<0 or self.inert+self.vapor<=0 or min(self.T,self.Cvi)<=0:raise ValueError('mixture')
    @property
    def n(self):return self.inert+self.vapor
    @property
    def Cv(self):return (self.inert*self.Cvi+self.vapor*CVV)/self.n
    def pressure(self,v):return self.n*R*self.T/v
    def pv(self,v):return self.vapor*R*self.T/v
    def U(self):return self.inert*self.Cvi*self.T+self.vapor*(U0+CVV*(self.T-T0))
    def update(self,old_void,new_void):
        if min(old_void,new_void)<=0:raise ValueError('void')
        return replace(self,T=self.T*(old_void/new_void)**(R/self.Cv))
def gas(n,pi,pv,Cvi=29.):
    s=n.state();T=s['t']+T0
    return Mix(pi*s['void']/(R*T),pv*s['void']/(R*T),T,Cvi)
def total(ns,gs):
    return {'water':math.fsum(n.W+g.vapor*MW for n,g in zip(ns,gs)), 'salt':math.fsum(n.S for n in ns),'inert':math.fsum(g.inert for g in gs),'energy':math.fsum(n.E+g.U()-n.Pc*n.state()['liquid_volume'] for n,g in zip(ns,gs))}
def exchange(n,g,access=True):
    """Instantaneous local equilibration of accessible finite stock; no gas paths.
    Entire remaining condensed/gas/internal energy solved together at common T.
    No exchange / no temperature relaxation at deliberately inaccessible site."""
    s=n.state()
    if not access:return n,g,{'dv_kg':0.,'status':'inaccessible'}
    if n.Pc!=0:raise ValueError('vapor closure excludes capillary/Kelvin correction')
    target(s) # reject preexisting high m / unsupported salt branch
    Wtot=n.W+MW*g.vapor; E0=n.E+g.U()
    if Wtot==0:return n,g,{'dv_kg':0.,'status':'no water'}
    if g.inert<=0:raise ValueError('positive inert stock required')
    def cand(v):
        W=Wtot-v
        if W<0:raise ValueError('negative stock')
        a=replace(n,W=W)
        stand=a.stem();emin=stand.energy(-35.,stand.solid());emax=stand.energy(0.,stand.high(0.))
        def evaluate(E):
            b=replace(a,E=E);st=b.state();h=replace(g,vapor=v/MW,T=st['t']+T0)
            return E+h.U()-E0,b,h,st
        if evaluate(emin)[0]>0 or evaluate(emax)[0]<0:raise ValueError('vapor exchange energy outside bracket')
        E=brentq(lambda E:evaluate(E)[0],emin,emax,xtol=1e-8)
        err,b,h,st=evaluate(E)
        if abs(err)>2e-7:raise ValueError('energy residual')
        pe,branch,m=target(st)
        # no liquid/ice left: dry pure-water gas may be below saturation.
        if pe is None:
            T=st['t']+T0;pe=p_ice(T)
        return h.pv(st['void'])-pe,b,h,st,pe,branch,m
    # finite saturated upper bound uses 612 Pa, cold bracket T>=238.15, void<=V.
    # Limit by stock; avoid far-out high-vapor endpoint if current supersaturated.
    upper=min(Wtot,MW*max(g.vapor,612*n.V/(R*238.15)))
    lo=cand(0.);hi=cand(upper)
    if lo[0]>1e-8:raise ValueError('negative-vapor equilibrium unsupported')
    if hi[0]<0:
        if upper<Wtot:raise ValueError('vapor root unbracketed')
        root=upper # all vapor, below saturation
    else:root=brentq(lambda v:cand(v)[0],0.,upper,xtol=1e-18)
    residual,b,h,st,pe,branch,m=cand(root)
    if abs(residual)>1e-6 and not (root==Wtot and residual<=0):raise ValueError('vapor active phase discontinuity / no equilibrium root')
    return b,h,{'dv_kg':(h.vapor-g.vapor)*MW,'status':branch,'m':m,'pv_Pa':h.pv(st['void']),'peq_Pa':pe,'residual_Pa':residual,'dE_cond_J':b.E-n.E,'dU_gas_J':h.U()-g.U()}
def step(ns,tubes,gs,dt,access,closure='all_solid'):
    if len(ns)!=len(gs) or len(ns)!=len(access):raise ValueError('shape')
    # real Q48 hydraulic+thermal+mechanical step with frozen composition; then vapor.
    a,b,m=q.step(ns,tubes,gs,dt,closure)
    nxt=[exchange(n,g,x) for n,g,x in zip(a,b,access)]
    return [x[0] for x in nxt],[x[1] for x in nxt],dict(hydraulic=m,exchange=[x[2] for x in nxt])
