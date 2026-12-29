"""Conservative spherical tracer / sensible + latent enthalpy transport.
Research only: prescribed non-divergent dry-mass circulation, no IX coupling.
Units SI, dry column mass fixed, dilute water; no momentum, radiation or fallout.
"""
import numpy as np
from dataclasses import dataclass
R=3389500.; G=3.71; CP=730.; LS=2.834e6; RV=461.5; EPS=18.01528/44.01
@dataclass
class Grid:
    ny:int; nx:int; p:float; u:float; eddy:float=0.
    def __post_init__(self):
        if self.ny<2 or self.nx<4 or self.p<=0: raise ValueError('grid')
        self.phi=np.linspace(-np.pi/2,np.pi/2,self.ny+1)
        self.lon=np.linspace(0,2*np.pi,self.nx+1)
        area=R**2*np.diff(np.sin(self.phi))[:,None]*2*np.pi/self.nx
        self.mass=np.broadcast_to(area*self.p/G,(self.ny,self.nx)).copy()
        # A streamfunction in kg/s, identical periodic endpoints, constant at poles.
        # u=equatorial zonal velocity for solid-body rotation; eddy is scale only.
        psi=self.p/G*R*(self.u*np.sin(self.phi[:,None])+self.eddy*np.cos(self.phi[:,None])**2*np.sin(self.lon[None,:]))
        psi[:,-1]=psi[:,0]; psi[0,:]=psi[0,0];psi[-1,:]=psi[-1,0]
        self.east=np.diff(psi,axis=0)[:,1:]
        self.north=-np.diff(psi,axis=1)
        assert np.all(self.north[[0,-1]]==0)
        self.out=np.maximum(self.east,0)+np.maximum(-np.roll(self.east,1,axis=1),0)+np.maximum(self.north[1:],0)+np.maximum(-self.north[:-1],0)
        self.dtmax=np.min(np.divide(self.mass,self.out,out=np.full_like(self.mass,np.inf),where=self.out>0))
        self.latc=(self.phi[1:]+self.phi[:-1])/2
        self.lonc=(self.lon[1:]+self.lon[:-1])/2
    def step(self,x,dt):
        # x shape (...,lat,lon): mass-specific or enthalpy-specific intensive.
        if dt<0 or dt>self.dtmax*(1+1e-12): raise ValueError('CFL')
        e=self.east*np.where(self.east>=0,x,np.roll(x,-1,axis=-1))
        n=np.zeros(x.shape[:-2]+(self.ny+1,self.nx))
        n[...,1:-1,:]=self.north[1:-1]*np.where(self.north[1:-1]>=0,x[...,:-1,:],x[...,1:,:])
        return x + dt*(np.roll(e,1,axis=-1)-e+n[...,:-1,:]-n[...,1:,:])/self.mass
    def run(self,x,t,cfl=.8):
        if not 0<cfl<=1 or t<0: raise ValueError('time')
        k=max(1,int(np.ceil(t/(cfl*self.dtmax))))
        for _ in range(k):
            x=self.step(x,t/k)
        return x,k
def qsat(T,p):
    # ice equilibrium approximation (constant sublimation enthalpy, triple reference)
    e=611.657*np.exp(LS/RV*(1/273.16-1/np.asarray(T)))
    # Dilute dry-column approximation. Actual tracer loading is constrained;
    # saturation e/p itself need not be below .01 at every hypothetical T,p.
    return EPS*e/p
def equilibrium(q,h,p):
    """Instantaneous ice/vapour partition at fixed dry-mass heat plus latent h.
    Only cold (150..250 K) dilute experiments; no rain/phase kinetics/surface.
    """
    lo=(h-LS*q)/CP;hi=h/CP
    if np.any(q<0) or np.any(lo<150) or np.any(hi>250): raise ValueError('outside ice-only domain')
    for _ in range(52):
        T=(lo+hi)/2
        v=np.minimum(q,qsat(T,p))
        high=CP*T+LS*v>h
        hi=np.where(high,T,hi);lo=np.where(high,lo,T)
    T=(lo+hi)/2; v=np.minimum(q,qsat(T,p))
    if np.any(v>0.01): raise ValueError('not dilute')
    return T,v,q-v
def centroid(g,x):
    return float(np.degrees(np.angle(np.sum(x*g.mass*np.exp(1j*g.lonc)[None,:])))%360)

def cooling_run(g,w,h,t,cap_flux=40.,target_k=180.,cfl=.8):
    """External hypothetical cold-sector heat exchange, finite flux ceiling W/m2.
    Account exported sensible+latent enthalpy in a separate ledger. Only cooling,
    not an actual Mars radiative scheme. Target is equilibrium temperature floor.
    """
    dt_limit=min(cfl*g.dtmax,1800.)
    n=max(1,int(np.ceil(t/dt_limit)));dt=t/n
    area=g.mass*G/g.p
    mask=(np.abs(g.latc[:,None])<np.deg2rad(40)) & (g.lonc[None,:]>np.deg2rad(45)) & (g.lonc[None,:]<np.deg2rad(85))
    exported=0.
    for _ in range(n):
        w,h=g.step(np.stack((w,h)),dt)
        floor=CP*target_k+LS*np.minimum(w,qsat(target_k,g.p))
        loss=np.where(mask,np.minimum(np.maximum(0,h-floor),cap_flux*area*dt/g.mass),0.)
        h=h-loss
        exported+=float(np.sum(loss*g.mass))
    return w,h,exported,n
