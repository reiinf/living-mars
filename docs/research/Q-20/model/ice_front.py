"""Finite-area water diffusion lab (SI units per projected m²). Stdlib only.

Steady flux is mass per horizontal area; 'bulk' D already contains the
porosity/tortuosity multiplier. The transient stores gas in phi*dx, not dx.
No code here runs in the live world. Conditions and sensible heat are imposed.
"""
from math import exp, log, sqrt, pi, isfinite
from dataclasses import dataclass

R=8.31446261815324
M=.01801528
RV=R/M
L_SUB=2.8365e6
RHO_ICE=917.
TREF=260.
PREF=600.

def ps_ice(T):
    """Murphy & Koop 2005 Eq 7, Pa. Keep within their ice domain."""
    if not 110<=T<=273.16: raise ValueError("ice T outside domain")
    return exp(9.550426-5723.265/T+3.53068*log(T)-.00728332*T)

def p_to_rho(p,T):
    if p<0 or T<=0: raise ValueError("negative p or T")
    return p/(RV*T)

def effective_D(T,P,dm_ref,dk_ref,*,porosity=1.,tortuosity=1.):
    """Harmonic combination. Inputs *free pore* m²/s; tau is obstruction
    convention D_bulk=(phi/tau)*D_free, not a path length ratio. For fitted
    already-bulk coefficients leave phi=tau=1. Infinite allows a one-law limit.
    """
    if T<=0 or P<=0 or min(dm_ref,dk_ref)<0 or not 0<=porosity<=1 or tortuosity<1: raise ValueError("bad D inputs")
    if min(dm_ref,dk_ref,porosity)==0: return 0.
    z=(P/PREF)*(TREF/T)**1.5/dm_ref+(TREF/T)**.5/dk_ref
    if not z>0: raise ValueError("both resistances zero")
    return porosity/(tortuosity*z)

def capillary_D(T,P,pore_r_m,phi,tau,d_free_ref=.00264):
    """Illustrative long straight cylindrical-pore D_K=(2r/3)*vbar.
    Not a fitted grain radius or a universally valid porous geometry.
    """
    if pore_r_m<0: raise ValueError("negative pore")
    return effective_D(T,P,d_free_ref,2*pore_r_m/3*sqrt(8*RV*TREF/pi),
                       porosity=phi,tortuosity=tau)

def steady_flux(rho_base,rho_ext,L,D,r_ext=0):
    """Steady trace Fick flux, positive outward, kg/m²/s; rho in kg/m³."""
    if min(rho_base,rho_ext,L,D,r_ext)<0: raise ValueError("negative constitutive input")
    if D==0 or r_ext==float('inf'): return 0.
    if L/D+r_ext<=0: raise ValueError("zero total resistance")
    return (rho_base-rho_ext)/(L/D+r_ext)

def clipped_between(x,lo,hi): return min(hi,max(lo,x))

def quasi_step(delta_rho,dt,*,ice,capacity,L,D,r_ext=0.,rho_frozen_bulk=None,
               heat_in=float("inf"),heat_sink=float("inf"),seed_empty=False):
    """Open prescribed steady reservoir or known delta_rho. No gas storage.
    If rho_frozen_bulk supplied the overburden grows on retreat of a pore-ice
    matrix. Fixed screen otherwise. No growth of regolith from a pure slab.
    Integral R*x+b*x²/2=delta_rho*dt; stop at ice/heat/front limits.
    """
    if not 0<=ice<=capacity or min(dt,L,D,r_ext,heat_in,heat_sink)<0 or (rho_frozen_bulk is not None and not 0<rho_frozen_bulk<=RHO_ICE):raise ValueError("infeasible initial state")
    if D==0 or r_ext==float('inf') or dt==0:return (0.,ice,L,0.)
    r0=r_ext+L/D
    if r0<=0: raise ValueError("zero starting resistance")
    b=0 if rho_frozen_bulk is None else 1/(D*rho_frozen_bulk)
    hi=min(ice,heat_in/L_SUB)
    lo=-min(capacity-ice,heat_sink/L_SUB, float('inf') if not b else L*rho_frozen_bulk) if ice>0 or seed_empty else 0.
    target=delta_rho*dt
    def integral(x):return x*(r0+.5*b*x)
    if target>=integral(hi): x=hi
    elif target<=integral(lo):x=lo
    else:x=2*target/(r0+sqrt(max(0.,r0*r0+2*b*target)))
    return (x,ice-x,L if not b else max(0.,L+x/rho_frozen_bulk),x*L_SUB)

def tdma(diag,links,rhs):
    """SPD tridiagonal matrix, offdiagonal -links; no large dependencies."""
    d=list(diag); y=list(rhs)
    for i,k in enumerate(links,1):
        m=k/d[i-1];d[i]-=m*k;y[i]+=m*y[i-1]
    y[-1]/=d[-1]
    for i in reversed(range(len(links))): y[i]=(y[i]+links[i]*y[i+1])/d[i]
    return y

@dataclass
class Column:
    """Trace, isothermal 1D nonreactive half-cell FV dry mantle.
    m: basal ice kg/m²; cap: maximum explicitly represented basal ice;
    rho: pore vapor kg/m³ *pore gas*; H=None -> maintained external chamber
    (signed exchanges counted); H finite -> conserved well-mixed headspace.
    r_ext is extra gas/surface resistance in s/m. No changes without a step.
    """
    m:float;cap:float;L:float;phi:float;D:float;T:float;rho:list
    H:float|None;air_rho:float;r_ext:float=0.;seed_empty:bool=False
    out:float=0.;heat:float=0.;positive:float=0.;deposited:float=0.;time:float=0.
    def __post_init__(self):
        if not (0<=self.m<=self.cap and self.L>0 and 0<self.phi<=1 and self.D>=0 and self.T>0 and self.r_ext>=0 and self.rho and min(self.rho)>=0 and self.air_rho>=0 and (self.H is None or self.H>0)): raise ValueError("bad column")
    def vapor_in_pores(self):return self.L*self.phi*sum(self.rho)/len(self.rho)
    def vapor_in_air(self): return 0. if self.H is None else self.H*self.air_rho
    def inventory(self):return self.m+self.vapor_in_pores()+self.vapor_in_air()+self.out
    def step(self,dt,*,heat_in=float("inf"),heat_sink=float("inf")):
        """Backward Euler in vapor with an active set limiting signed interface
        mass and latent heat (J/m² supplied/removed *over this step*). Re-solve
        with the constrained Neumann flux; do NOT clip lysimeter flux afterward.
        Finite H closed (sum of transfers equals change in H); open H=None logs
        signed exchange into an ideal maintained chamber. No hidden reservoir.
        """
        if not dt>0 or min(heat_in,heat_sink)<0: raise ValueError("bad time/budget")
        self.time+=dt
        if self.D==0:return {"front_kg_m2":0.,"upper_kg_m2":0.,"heat_J_m2":0.}
        n=len(self.rho);dx=self.L/n;v=self.phi*dx;k=self.D/dx;k0=2*k
        ke=1/(.5/k+self.r_ext)
        s=p_to_rho(ps_ice(self.T),self.T)
        def solve(limit=None):
            cap=[v/dt]*n;old=list(self.rho)
            links=[k]*(n-1)
            if self.H is not None:
                cap.append(self.H/dt);old.append(self.air_rho);links.append(ke)
            d=list(cap);y=[u*z for u,z in zip(old,cap)]
            for j,g in enumerate(links):d[j]+=g;d[j+1]+=g
            if self.H is None:d[-1]+=ke;y[-1]+=ke*self.air_rho
            if limit is None:d[0]+=k0;y[0]+=k0*s
            else:y[0]+=limit/dt
            return tdma(d,links,y)
        z=solve()
        dm=dt*k0*(s-z[0])
        lo=-min(self.cap-self.m,heat_sink/L_SUB) if self.m>0 or self.seed_empty else 0.
        hi=min(self.m,heat_in/L_SUB)
        if dm<lo or dm>hi:
            dm=clipped_between(dm,lo,hi);z=solve(dm)
        if min(z)<-1e-14:raise ArithmeticError("negative gas")
        dr=dt*ke*(z[n-1]-(self.air_rho if self.H is None else z[n]))
        self.rho=z[:n];self.m-=dm
        if self.H is None:self.out+=dr
        else:self.air_rho=z[n]
        q=L_SUB*dm;self.heat+=q
        self.positive+=max(0.,dm);self.deposited+=max(0.,-dm)
        return {"front_kg_m2":dm,"upper_kg_m2":dr,"heat_J_m2":q}

def repeat(col,dt,n,**limits):
    for _ in range(n):col.step(dt,**limits)
    return col
