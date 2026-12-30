"""Research-only finite slab and grey atmosphere source step, SI, flat sphere."""
from dataclasses import dataclass
import numpy as np
SOL=88775.244; YEAR=686.98*86400; E=.0934
OB=np.deg2rad(25.19); PERI=np.deg2rad(251)
SIGMA=5.670374419e-8; S0=586.2
@dataclass(frozen=True)
class Forcing:
    albedo: float=.25
    absorptivity: float=.2
    sw_air: float=.05
    surface_capacity: float=40000.
    sensible: float=.2
    solar: float=S0
    dt_max: float=120.
    def __post_init__(self):
        a,b,c,C,k,s,h=(self.albedo,self.absorptivity,self.sw_air,self.surface_capacity,self.sensible,self.solar,self.dt_max)
        if not np.all(np.isfinite([a,b,c,C,k,s,h])) or not(0<=a<=1 and 0<=b<=1 and 0<=c<=1 and C>0 and k>=0 and s>=0 and h>0): raise ValueError("invalid forcing parameters")
def mean_anomaly_at(ls):
    nu=np.deg2rad(ls)-PERI
    ea=2*np.arctan2(np.sqrt(1-E)*np.sin(nu/2),np.sqrt(1+E)*np.cos(nu/2))
    return ea-E*np.sin(ea)
def sun(t,ls0=0.,longitude0=0.,solar=S0):
    """Fixed mean solar phase, t=0 local noon at longitude0 and initial Ls."""
    M=(mean_anomaly_at(ls0)+2*np.pi*t/YEAR)%(2*np.pi); ea=M
    for _ in range(8): ea-=(ea-E*np.sin(ea)-M)/(1-E*np.cos(ea))
    nu=2*np.arctan2(np.sqrt(1+E)*np.sin(ea/2),np.sqrt(1-E)*np.cos(ea/2))
    ls=(nu+PERI)%(2*np.pi); d=np.arcsin(np.sin(OB)*np.sin(ls))
    lon=np.deg2rad(longitude0)-2*np.pi*(t%SOL)/SOL
    return np.array([np.cos(d)*np.cos(lon),np.cos(d)*np.sin(lon),np.sin(d)]),solar/(1-E*np.cos(ea))**2,np.rad2deg(ls)
def flux(xyz,t,f,ls0=0.,longitude0=0.):
    v,S,_=sun(t,ls0,longitude0,f.solar)
    return S*np.maximum(0,xyz@v)
def tendencies(ts,ta,incident,f):
    """Surface black IR, air single grey layer, SW one absorption each direction."""
    d=f.sw_air
    sw_ground=(1-f.albedo)*(1-d)*incident
    reflected=f.albedo*(1-d)*incident
    sw_air=d*(incident+reflected); reflected_space=(1-d)*reflected
    up_surface=SIGMA*ts**4; absorbed=f.absorptivity*up_surface
    air_ir=f.absorptivity*SIGMA*ta**4
    olr=(1-f.absorptivity)*up_surface+air_ir
    sensible=f.sensible*(ts-ta)
    surf=sw_ground+air_ir-up_surface-sensible
    air=sw_air+absorbed-2*air_ir+sensible
    return surf,air,sw_ground,sw_air,olr,reflected_space,sensible
def source(q,surface,xyz,cp,t,dt,f=Forcing(),ls0=0.,longitude0=0.):
    """q N×5: mass, tangent momentum, total energy (z=0); surface N J/m².
    Updated copies and local per-area ledger. Explicit thermal substeps,
    midpoint solar geometry, no clipping or compensation."""
    q=np.array(q,float,copy=True); surface=np.array(surface,float,copy=True)
    if q.ndim!=2 or q.shape[1]!=5 or surface.shape!=(len(q),) or xyz.shape!=(len(q),3): raise ValueError("shape")
    if not np.all(np.isfinite(q)) or not np.all(np.isfinite(surface)) or not np.all(np.isfinite(xyz)) or not np.isfinite(cp) or cp<=0 or not np.isfinite(t) or not np.isfinite(dt) or dt<0: raise ValueError("invalid state")
    if not np.allclose(np.sum(xyz*xyz,axis=1),1.,rtol=0,atol=1e-10):raise ValueError("invalid direction")
    mass=q[:,0]
    if np.min(mass)<=0 or np.min(surface)<=0:raise ValueError("nonpositive reservoir")
    air_capacity=mass*cp; ke=.5*np.sum(q[:,1:4]**2,axis=1)/mass
    if np.min(q[:,4]-ke)<=0:raise ValueError("nonpositive thermal energy")
    ledger={k:np.zeros(len(q)) for k in ['surfaceSW','airSW','OLR','reflectedSW','sensible','incident']}
    last=t+dt; steps=0
    while t<last:
        ts=surface/f.surface_capacity; ta=(q[:,4]-ke)/air_capacity
        rate_s=(4*SIGMA*ts**3+f.sensible)/f.surface_capacity
        rate_a=(8*f.absorptivity*SIGMA*ta**3+f.sensible)/air_capacity
        h=min(last-t,f.dt_max,.2/max(1e-30,np.max(rate_s),np.max(rate_a)))
        inc=flux(xyz,t+h/2,f,ls0,longitude0)
        fs,fa,sg,sa,olr,refl,H=tendencies(ts,ta,inc,f)
        next_s=surface+h*fs; next_E=q[:,4]+h*fa
        if not np.all(np.isfinite(next_s)) or not np.all(np.isfinite(next_E)) or min(next_s.min(),(next_E-ke).min())<=0:
            raise FloatingPointError("nonpositive updated reservoir")
        surface=next_s;q[:,4]=next_E
        for key,val in zip(ledger,[sg,sa,olr,refl,H,inc]):ledger[key]+=h*val
        steps+=1
        if steps>1_000_000 or t+h==t: raise ValueError("time step guard")
        t+=h
    return q,surface,ledger
