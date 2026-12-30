"""Flat, vertically hydrostatic, vertically isothermal dry column benchmark.
Effective integrated Euler EOS P_i=R sigma T, E=sigma cp T + K.
No spherical dynamics, moisture, vertical waves, real radiative model.
"""
import numpy as np
from dataclasses import dataclass

@dataclass(frozen=True)
class Params:
    dx:float
    R:float=188.9
    cp:float=735.
    g:float=3.71
    cfl:float=.35
    @property
    def gamma(self):return 1+self.R/self.cp

def state(s,u,T,p):
    s,u,T=np.broadcast_arrays(s,u,T)
    return np.array([s,s*u,s*(p.cp*T+.5*u*u)])

def variables(U,p):
    s,m,E=U
    u=m/s
    T=(E/s-.5*u*u)/p.cp
    if np.any(~np.isfinite(U)) or np.any(s<=0) or np.any(T<=0): raise ValueError("nonpositive or invalid state")
    P=s*p.R*T
    return s,u,T,P

def flux(U,p,work=True):
    s,u,T,P=variables(U,p)
    F=U*u
    F[1]+=P
    if work:F[2]+=P*u
    return F

def integrate(U,p,duration,heat=None,work=True):
    U=U.copy(); t=0.; steps=0; Q=0.; minT=1e9; mins=1e9
    while t<duration:
        s,u,T,P=variables(U,p)
        speed=np.abs(u)+np.sqrt(p.gamma*P/s)
        dt=min(duration-t,p.cfl*p.dx/np.max(speed))
        v=np.roll(U,-1,axis=1)
        F=.5*(flux(U,p,work)+flux(v,p,work))-.5*np.maximum(speed,np.roll(speed,-1))*(v-U)
        U-=dt/p.dx*(F-np.roll(F,1,axis=1))
        if heat is not None:
            R=np.asarray(heat(t+dt/2)); U[2]+=dt*R
            Q+=float(np.sum(np.broadcast_to(R,U[2].shape))*dt*p.dx)
        s,u,T,P=variables(U,p)
        mins=min(mins,s.min());minT=min(minT,T.min())
        t+=dt;steps+=1
    return U,dict(steps=steps,minT=float(minT),mins=float(mins),heat_J_per_m=Q)

def ledger(U,p):
    s,u,T,P=variables(U,p)
    # Vertically integrated internal and gravitational energy separately.
    return np.array([np.sum(s)*p.dx,np.sum(s*u)*p.dx,np.sum(s*(p.cp-p.R)*T)*p.dx,np.sum(s*p.R*T)*p.dx,np.sum(.5*s*u*u)*p.dx])
