"""Finite two-species gas-tube transfer plus actual Q50/Q48 operators. No IX."""
from pathlib import Path
from dataclasses import dataclass,replace
import sys,importlib.util,math
P=Path(__file__).resolve().parents[2]/'Q-50/vapor-pore/model.py'
s=importlib.util.spec_from_file_location('q57_vapor',P);v=importlib.util.module_from_spec(s);sys.modules[s.name]=v;s.loader.exec_module(v)
q=v.q;R=v.R;MW=v.MW;MC=.0440095
@dataclass(frozen=True)
class Path:
    a:int;b:int;r:float=.00025;L:float=.1;mu:float=1.4e-5;count:int=1;Dscale:float=1.;adv:bool=True;diff:bool=True
    def __post_init__(self):
        if type(self.a)!=int or type(self.b)!=int or self.a==self.b or min(self.a,self.b)<0 or type(self.count)!=int or self.count<0 or not all(math.isfinite(x) for x in (self.r,self.L,self.mu,self.Dscale)) or min(self.r,self.L,self.mu)<=0 or self.Dscale<0:raise ValueError('gas path')
def D12(T,P):
    if not 238.15<=T<=310 or not math.isfinite(P) or P<=0:raise ValueError('diffusivity scenario')
    return 1.654e-5*(T/273.15)**1.5*101300/P
def h_i(g):return (g.Cvi+R)*g.T
def h_v(g):return v.U0+v.CVV*(g.T-v.T0)+R*g.T
def from_U(g,ni,nv,U):
    if min(ni,nv)<0 or ni+nv<=0:raise ValueError('gas stock; refine')
    T=(U-nv*(v.U0-v.CVV*v.T0))/(ni*g.Cvi+nv*v.CVV)
    if not 238.15<=T<=310:raise ValueError('gas energy temperature domain')
    return v.Mix(ni,nv,T,g.Cvi)
def transfer(a,b,Va,Vb,e,dt):
    if not all(math.isfinite(x) and x>0 for x in (Va,Vb,dt)):raise ValueError('fixed gas volumes/step')
    if a.Cvi!=b.Cvi:raise ValueError('single shared inert species heat capacity')
    if e.count==0:return a,b,dict(adv_i=0.,adv_v=0.,diff_v=0.,H_adv=0.,H_diff=0.,kn=0.,Re=0.,Mach=0.,status='disconnected')
    def support(a,b):
        Pa,Pb=a.pressure(Va),b.pressure(Vb);T=.5*(a.T+b.T);P=.5*(Pa+Pb)
        if min(a.T,b.T)<238.15 or max(a.T,b.T)>310 or max(Pa,Pb)/min(Pa,Pb)>1.2 or abs(a.T-b.T)>15:raise ValueError('near-isothermal modest-head gas tube domain')
        if max(a.vapor/a.n,b.vapor/b.n)>.25:raise ValueError('dilute gas mixture guard')
        # Hudson water/CO2 mean-free-path order proxy. Radius denominator conservative.
        kn=9e-6*(max(a.T,b.T)/200)*(600/min(Pa,Pb))/e.r
        if kn>.01:raise ValueError('continuum tube Kn guard')
        if e.L<20*e.r:raise ValueError('tube aspect ratio')
        return Pa,Pb,T,P,kn
    Pa,Pb,T,P,kn=support(a,b);orig=(a,b)
    # Isothermal compressible Poiseuille with mean T, same mixture μ scenario.
    ndot=e.count*math.pi*e.r**4*(Pa-Pb)*(Pa+Pb)/(16*e.mu*e.L*R*T) if e.adv else 0.
    src=a if ndot>=0 else b;dst=b if ndot>=0 else a
    # Nominal low-pressure end max velocity and source mixture molecular mass proxy.
    speed=abs(ndot)*R*max(a.T,b.T)/(min(Pa,Pb)*e.count*math.pi*e.r**2)
    mm=(src.inert*MC+src.vapor*MW)/src.n
    rho=max(Pa/(R*a.T),Pb/(R*b.T))*max(MC,MW)
    Re=rho*speed*2*e.r/e.mu;Ma=speed/math.sqrt((1+R/src.Cv)*R*min(a.T,b.T)/mm)
    if Re>1000 or .05*Re*2*e.r>e.L or Ma>.1:raise ValueError('laminar developed low-Mach gas domain')
    dn=ndot*dt
    if abs(dn)>.05*src.n:raise ValueError('gas advection dt, refine')
    di=dn*src.inert/src.n;dw=dn*src.vapor/src.n
    H=di*h_i(src)+dw*h_v(src)
    if dn:
        a=from_U(a,a.inert-di,a.vapor-dw,a.U()-H)
        b=from_U(b,b.inert+di,b.vapor+dw,b.U()+H)
        if (Pa-Pb)*(a.pressure(Va)-b.pressure(Vb)) < -1e-10:raise ValueError('gas pressure overshoot, refine')
    # Equimolar binary Fick diffusion in molar-average frame; counterflow inert.
    # Pressure/thermal diffusion not modeled; close-head, close-T support above.
    Pa2,Pb2,T2,P2,kn2=support(a,b)
    xa,xb=a.vapor/a.n,b.vapor/b.n
    x=e.count*math.pi*e.r**2/e.L*D12(T2,P2)*e.Dscale*P2/(R*T2)*(xa-xb)*dt if e.diff else 0.
    # Equimolar counterflux changes composition but not local total moles.
    if abs(x) > abs(xa-xb)/(1/a.n+1/b.n)+1e-18:raise ValueError('diffusion reversal, refine')
    if (x>0 and (x>a.vapor or x>b.inert)) or (x<0 and (-x>b.vapor or -x>a.inert)):raise ValueError('diffusion finite stock, refine')
    Hv=x*(h_v(a)-h_i(b)) if x>=0 else x*(h_v(b)-h_i(a))
    if x:
        a=from_U(a,a.inert+x,a.vapor-x,a.U()-Hv)
        b=from_U(b,b.inert-x,b.vapor+x,b.U()+Hv)
        support(a,b)
    return a,b,dict(adv_i=di,adv_v=dw,diff_v=x,H_adv=H,H_diff=Hv,kn=max(kn,kn2),Re=Re,Mach=Ma,status='open',P_before=[Pa,Pb],P_after=[a.pressure(Va),b.pressure(Vb)],x_before=[orig[0].vapor/orig[0].n,orig[1].vapor/orig[1].n],x_after=[a.vapor/a.n,b.vapor/b.n])
def step(ns,tubes,gs,paths,dt,access):
    if len(ns)!=len(gs) or len(ns)!=len(access) or not math.isfinite(dt) or dt<=0 or any(max(e.a,e.b)>=len(ns) for e in paths):raise ValueError('step shape')
    # Keep Q50 no-path operator exactly; transfer after Q48 advection / phase update,
    # before Q50 accessible thermal/vapor equilibrium. For multiple paths sequential
    # local update keeps finite stocks; operator convergence tested.
    a,b,hy=q.step(ns,tubes,gs,dt,'all_solid')
    flows=[];vol=[n.state()['void'] for n in a]
    for e in paths:
        b[e.a],b[e.b],f=transfer(b[e.a],b[e.b],vol[e.a],vol[e.b],e,dt)
        flows.append(dict(a=e.a,b=e.b,**f))
    out=[v.exchange(n,g,x) for n,g,x in zip(a,b,access)]
    return [x[0] for x in out],[x[1] for x in out],dict(hydraulic=hy,gas=flows,exchange=[x[2] for x in out])
