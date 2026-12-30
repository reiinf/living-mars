"""Conservative passive tracers on the same mass flux as dynamical core.
Absolute mass in kg, oriented interface flux kg/s, time s.
Fields are advected inventories, not additional mass in approximate dry dynamics.
"""
import numpy as np
CP=730.; LS=2.834e6; RV=461.5; EPS=18.01528/44.01; G=3.71

def advect(m0,m1,flux,dt,l,r,ext):
    m0,m1,flux,ext=map(lambda x:np.asarray(x,float),(m0,m1,flux,ext))
    l,r=np.asarray(l,int),np.asarray(r,int)
    n=len(m0)
    if m0.shape!=m1.shape or m0.ndim!=1 or ext.ndim!=2 or ext.shape[1]!=n or flux.shape!=l.shape or r.shape!=l.shape: raise ValueError("shape")
    if not all(np.isfinite(x).all() for x in (m0,m1,flux,ext)) or np.any(m0<=0) or np.any(m1<=0) or np.any(ext<0) or not np.isfinite(dt) or dt<0: raise ValueError("invalid state")
    donor=np.where(flux>=0,l,r); receiver=np.where(flux>=0,r,l)
    transfer=np.abs(flux)*dt
    out=np.bincount(donor,weights=transfer,minlength=n)
    incoming=np.bincount(receiver,weights=transfer,minlength=n)
    # Check that the dynamical dry mass really used this same flux.
    if np.max(np.abs(m0-out+incoming-m1)/m0)>2e-12: raise ValueError("mass/flux mismatch")
    if np.any(out>m0): raise ValueError("outgoing mass exceeds donor (CFL)")
    conc=ext/m0
    return np.array([c*(m0-out)+np.bincount(receiver,weights=transfer*c[donor],minlength=n) for c in conc])

def qsat(T,p):
    return EPS*611.657*np.exp(LS/RV*(1/273.16-1/np.asarray(T)))/p

def phase(w,h,p):
    """Optional diagnostic phase equilibrium for cold dilute parcel bookkeeping.
    h = CP*T + LS*v per kg dry mass. No energy feedback or precipitation.
    """
    w,h,p=map(lambda x:np.asarray(x,float),(w,h,p))
    lo=(h-LS*w)/CP; hi=h/CP
    if np.any(w<0) or np.any(lo<150) or np.any(hi>250) or np.any(p<=0) or np.any(w>1e-2):
        raise ValueError("cold dilute domain")
    for _ in range(52):
        t=(lo+hi)/2
        v=np.minimum(w,qsat(t,p))
        high=CP*t+LS*v>h
        hi=np.where(high,t,hi);lo=np.where(high,lo,t)
    t=(lo+hi)/2; v=np.minimum(w,qsat(t,p))
    return t,v,w-v

class Ledger:
    def __init__(self,m0,water,enthalpy,uniform=0.25):
        self.ext=np.array([water,enthalpy,np.broadcast_to(uniform,m0.shape)])*m0
        self.initial=self.ext.sum(axis=1)
        self.steps=0
        self.max_error=0.
        self.max_uniform_error=0.
        self.max_donor_fraction=0.
        self.uniform=uniform
    def callback(self,q0,q1,f,dt,mesh):
        m0,m1=q0[:,0]*mesh.area,q1[:,0]*mesh.area
        self.ext=advect(m0,m1,f,dt,mesh.l,mesh.r,self.ext)
        self.steps+=1
        self.max_error=max(self.max_error,float(np.max(np.abs(self.ext.sum(axis=1)-self.initial)/np.maximum(1.,np.abs(self.initial)))))
        self.max_uniform_error=max(self.max_uniform_error,float(np.max(np.abs(self.ext[2]/m1-self.uniform))))
        out=np.bincount(np.where(f>=0,mesh.l,mesh.r),weights=np.abs(f)*dt,minlength=len(m0))
        self.max_donor_fraction=max(self.max_donor_fraction,float(np.max(out/m0)))
