"""Finite two-phase piston benchmark, not a Mars transport implementation.
SI units, constant T, one incompressible liquid and ideal gas; no gas dissolution.
G = kg Ag/(2 mu_g Lg) [m^3/(Pa s)]; gas inventory is nRT [Pa m^3].
"""
from dataclasses import dataclass, replace
from math import sqrt, isfinite
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

@dataclass(frozen=True)
class Column:
    A: float; theta: float; depth: float; donor: float; donor_area: float
    gas: float; p0: float; rho: float; mu: float; k: float; pc: float
    gravity: float; cosine: float; G: float; inlet: float=0
    connected: bool=True
    @property
    def cap(self): return min(self.depth * self.A*self.theta, self.donor)
    def drive(self,v): return self.pc+self.inlet+self.rho*self.gravity*((self.donor-v)/self.donor_area+self.cosine*v/(self.A*self.theta))
    def check(self):
        if not all(isfinite(x) for x in vars(self).values()): raise ValueError("nonfinite")
        if min(self.A,self.theta,self.depth,self.donor_area,self.gas,self.p0,self.rho,self.mu)<=0 or min(self.k,self.G,self.donor,self.pc,self.gravity)<0 or not -1<=self.cosine<=1 or self.theta>1:
            raise ValueError("invalid input")
        if self.cap>self.gas*(1+1e-14): raise ValueError("gas volume smaller than displacement capacity")

def sealed_bound(c):
    c.check()
    if not c.connected or c.k==0 or c.cap==0 or c.drive(0)<=0: return 0.
    # first crossing: F(v) quadratic and F(0)>0; unique first root within cap
    def f(v): return (c.p0+c.drive(v))*(c.gas-v)-c.p0*c.gas
    if f(c.cap)>=0: return c.cap
    return brentq(f,0,c.cap,xtol=1e-17)

def simulate(c,t,mode="finite",rtol=2e-8):
    c.check()
    if not isfinite(t) or t<0 or mode not in ("finite","vented"): raise ValueError("invalid time/mode")
    # Integrate normalized front squared and normalized ideal-gas inventory.
    # Stop infinitesimally short of a singular zero-volume gas endpoint only.
    cap=min(c.cap,c.gas*(1-1e-7))
    if not c.connected or c.k==0 or cap==0 or t==0 or c.drive(0)<=0:
        return dict(volume=0., gas_fraction=1., pressure=c.p0, vented_fraction=0., time=t, reason="no movement")
    xcap=(cap/c.gas)**2
    coeff=2*c.k*c.A*c.A*c.theta/(c.mu*c.gas**2)
    def f(_,s):
        v=c.gas*sqrt(max(0,min(s[0],xcap)))
        pg=c.p0 if mode=="vented" else c.p0*s[1]/(1-v/c.gas)
        # dp/dt derived from compressible steady Darcy. No artificial gas addition.
        dx=coeff*max(0,c.drive(v)+c.p0-pg)
        dn=0. if mode=="vented" else -c.G*(pg*pg-c.p0*c.p0)/(c.p0*c.gas)
        return dx,dn
    def event(_,s):return s[0]-xcap
    event.terminal=True;event.direction=1
    r=solve_ivp(f,[0,t],[0,1.],method="Radau",atol=[rtol*1e-3,rtol*1e-3],rtol=rtol,events=event)
    if not r.success: raise RuntimeError(r.message)
    v=c.gas*sqrt(max(0,min(r.y[0,-1],xcap)))
    n=1-v/c.gas if mode=="vented" else r.y[1,-1]
    pg=c.p0*n/(1-v/c.gas)
    if n < -1e-9 or n > 1+1e-9 or pg<c.p0*(1-1e-5): raise RuntimeError("gas ledger violated")
    return dict(volume=v,gas_fraction=n,pressure=pg,vented_fraction=1-n,time=float(r.t[-1]),
                reason=("gas-endpoint" if abs(c.cap-c.gas)<c.gas*1e-14 else "capacity") if len(r.t_events[0]) else "elapsed")
