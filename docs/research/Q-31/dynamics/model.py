"""Research isothermal hydrostatic column, local periodic Cartesian f-plane.
State sigma [kg/m2], east/north momentum densities [kg/(m s)].
This is barotropic, not a GCM or coupled thermodynamic engine.
"""
import numpy as np
from dataclasses import dataclass

@dataclass(frozen=True)
class Parameters:
    dx: float
    dy: float
    temperature: float=210.
    Rgas: float=188.92  # specific CO2 gas constant
    g: float=3.71
    f: float=0.
    drag: float=0.
    cfl: float=.4
    @property
    def cs2(self): return self.Rgas*self.temperature

def state(sigma,u=0.,v=0.):
    return np.array([sigma,sigma*u,sigma*v], dtype=float)

def equilibrium(z,p,mean_sigma):
    a=np.exp(-p.g*(z-z.min())/p.cs2)
    return mean_sigma*a/a.mean()

def dt_bound(q,p):
    c=np.sqrt(p.cs2)
    return p.cfl/((np.max(np.abs(q[1]/q[0]))+c)/p.dx+(np.max(np.abs(q[2]/q[0]))+c)/p.dy)

def flux(q,k,c2):
    # k spatial direction; momentum component indices k+1
    u=q[k+1]/q[0]
    f=q*u
    f[k+1]+=c2*q[0]
    return f

def faces(q,z,p,k):
    """Common mass/transverse flux; paired source-adjusted normal fluxes.
    Hydrostatic reconstruction exact at sigma exp(g z/c^2)=const.
    First order, local Cartesian. Axes array y=1, x=2.
    """
    a=2-k
    qr=np.roll(q,-1,axis=a); zr=np.roll(z,-1,axis=a-1)
    zh=np.maximum(z,zr)
    l=q*np.exp(-p.g*(zh-z)/p.cs2)
    r=qr*np.exp(-p.g*(zh-zr)/p.cs2)
    sl=np.abs(l[k+1]/l[0])+np.sqrt(p.cs2)
    sr=np.abs(r[k+1]/r[0])+np.sqrt(p.cs2)
    F=.5*(flux(l,k,p.cs2)+flux(r,k,p.cs2)-np.maximum(sl,sr)*(r-l))
    left=F.copy(); right=F.copy()
    left[k+1]+=p.cs2*(q[0]-l[0])
    right[k+1]+=p.cs2*(qr[0]-r[0])
    return left,right

def energy(q,z,p,reference=1.):
    """Barotropic energy/free-energy (not physical total thermal energy).
    Cell area considered; constant reference unit kg/m² fixes log.
    """
    s=q[0]; kin=(q[1]**2+q[2]**2)/(2*s)
    return float((kin+p.cs2*s*np.log(s/reference)+p.g*z*s).sum()*p.dx*p.dy)

def rot_drag(q,p,dt):
    # east derivative +f v, north derivative -f u.
    out=q.copy(); angle=p.f*dt
    a,b=q[1],q[2]; d=np.exp(-p.drag*dt)
    out[1]=d*(np.cos(angle)*a+np.sin(angle)*b)
    out[2]=d*(-np.sin(angle)*a+np.cos(angle)*b)
    heat=float((((a*a+b*b)-out[1]**2-out[2]**2)/(2*q[0])).sum()*p.dx*p.dy)
    return out,heat

def run(q,z,p,seconds):
    assert q.shape[0]==3 and z.shape==q.shape[1:]
    if seconds<0 or p.dx<=0 or p.dy<=0 or p.temperature<=0 or p.drag<0 or not 0<p.cfl<=.45:
        raise ValueError("invalid input")
    if not np.all(np.isfinite(q)) or not np.all(np.isfinite(z)) or np.min(q[0])<=0:
        raise ValueError("nonfinite/nonpositive state")
    q=q.copy(); total=0.; steps=0; heat=0.; horizontal_ledger=0.; energy0=energy(q,z,p); min_sigma=float(q[0].min())
    while total<seconds:
        dt=min(dt_bound(q,p),seconds-total)
        a,b=faces(q,z,p,0); c,d=faces(q,z,p,1)
        E=energy(q,z,p)
        q-=dt*((a-np.roll(b,1,axis=2))/p.dx+(c-np.roll(d,1,axis=1))/p.dy)
        if not np.all(np.isfinite(q)) or np.min(q[0])<=0: raise ValueError("CFL or topography positivity violated")
        horizontal_ledger+=energy(q,z,p)-E
        q,h=rot_drag(q,p,dt)
        heat+=h
        min_sigma=min(min_sigma,float(q[0].min()))
        total+=dt; steps+=1
        if steps>1_000_000: raise ValueError("runtime guard")
    return q,dict(steps=steps,min_sigma=min_sigma,drag_heat=heat,horizontal_energy_change=horizontal_ledger,
                  energy0=energy0,energy1=energy(q,z,p),
                  energy_closure=energy(q,z,p)-energy0+heat-horizontal_ledger)
