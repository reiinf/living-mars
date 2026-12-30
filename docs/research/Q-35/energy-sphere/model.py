"""Research-only flat spherical integrated hydrostatic Euler with energy.
Geometry imported unchanged from Q33. Prognostic dry column mass, tangent
momentum, integrated column internal + vertical gravitational + horizontal KE.
"""
import sys, importlib.util
from pathlib import Path
_spec=importlib.util.spec_from_file_location('q33_mesh',Path(__file__).resolve().parents[2]/'Q-33'/'sphere'/'model.py')
_geo=importlib.util.module_from_spec(_spec);sys.modules[_spec.name]=_geo;_spec.loader.exec_module(_geo)
Mesh,transport=_geo.Mesh,_geo.transport
import numpy as np
from dataclasses import dataclass

@dataclass(frozen=True)
class Parameters:
    R: float=188.92
    cp: float=735.
    g: float=3.71
    rotation: float=7.088e-5
    drag: float=0.
    cfl: float=.35
    @property
    def gamma(self):return 1+self.R/self.cp

def state(s,T,mesh,p,u=None):
    s,T=np.broadcast_to(s,(mesh.n,)),np.broadcast_to(T,(mesh.n,))
    u=np.zeros((mesh.n,3)) if u is None else np.asarray(u,float)
    return np.column_stack((s,s[:,None]*u,s*(p.cp*T+.5*np.sum(u*u,axis=1))))

def vars(q,p):
    s=q[:,0]; u=q[:,1:4]/s[:,None]; T=(q[:,4]/s-.5*np.sum(u*u,axis=1))/p.cp
    if not np.all(np.isfinite(q)) or np.min(s)<=0 or np.min(T)<=0:
        raise ValueError('invalid mass/energy/temperature')
    return s,u,T,p.R*s*T

def bound(q,m,p):
    s,u,T,P=vars(q,p)
    a=np.linalg.norm(u,axis=1)+np.sqrt(p.gamma*p.R*T)
    f=np.maximum(a[m.l],a[m.r])*m.length
    return p.cfl*np.min(m.area/m.accumulate(f,f))

def step(q,m,p,dt,heat=None,work=True):
    s,u,T,P=vars(q,p); l,r=m.l,m.r
    ul=transport(u[l],m.xyz[l],m.mid);ur=transport(u[r],m.xyz[r],m.mid)
    n=m.normal; un=np.sum(ul*n,axis=1);vn=np.sum(ur*n,axis=1)
    lam=np.maximum(abs(un)+np.sqrt(p.gamma*p.R*T[l]),abs(vn)+np.sqrt(p.gamma*p.R*T[r]))
    F=.5*(s[l]*un+s[r]*vn-lam*(s[r]-s[l]))
    M=.5*((s[l]*un)[:,None]*ul+(s[r]*vn)[:,None]*ur-lam[:,None]*(s[r,None]*ur-s[l,None]*ul))
    Pface=.5*(P[l]+P[r])
    # subtract cell local pressure to close discrete tangent metric; exact uniform rest
    Ml=transport(M+(Pface-P[l])[:,None]*n,m.mid,m.xyz[l])
    Mr=transport(M+(Pface-P[r])[:,None]*n,m.mid,m.xyz[r])
    El,Er=q[l,4],q[r,4]
    # One common energy flux, including pressure work unless negative control.
    H=.5*((El+(P[l] if work else 0))*un+(Er+(P[r] if work else 0))*vn-lam*(Er-El))
    L=m.length
    nxt=q+dt/m.area[:,None]*m.accumulate(np.column_stack((-F,-Ml,-H))*L[:,None],np.column_stack((F,Mr,H))*L[:,None])
    vars(nxt,p)
    # Tiny radial roundoff removed; rotation preserves norm, drag converts
    # kinetic loss into internal energy via invariant total energy.
    mom=nxt[:,1:4]; mom=mom-np.sum(mom*m.xyz,axis=1)[:,None]*m.xyz
    angle=2*p.rotation*m.xyz[:,2]*dt
    nxt[:,1:4]=np.exp(-p.drag*dt)*(np.cos(angle)[:,None]*mom-np.sin(angle)[:,None]*np.cross(m.xyz,mom))
    absorbed=0.
    if heat is not None:
        Q=np.broadcast_to(heat,(m.n,));nxt[:,4]+=Q*dt;absorbed=float(np.sum(m.area*Q)*dt)
    vars(nxt,p)
    return nxt,F,absorbed

def run(q,m,p,seconds,heat=None,work=True):
    if not np.isfinite(seconds) or seconds<0 or p.cp<=0 or p.R<=0 or not 0<p.cfl<=.45 or p.drag<0:
        raise ValueError('invalid inputs')
    q=np.asarray(q,float).copy()
    if q.shape!=(m.n,5):raise ValueError('shape')
    vars(q,p)
    if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
    a=m.area; mass0=float(a@q[:,0]); E0=float(a@q[:,4]); t=0.; steps=0; Q=0.; minT=float('inf');mins=float('inf');peak=0.
    while t<seconds:
        dt=min(seconds-t,bound(q,m,p))
        q,F,dQ=step(q,m,p,dt,None if heat is None else heat(t+dt/2),work)
        s,u,T,P=vars(q,p)
        minT=min(minT,float(T.min()));mins=min(mins,float(s.min()));peak=max(peak,float(np.linalg.norm(u,axis=1).max()))
        Q+=dQ;t+=dt;steps+=1
        if steps>1_000_000:raise ValueError('runtime guard')
    mass=float(a@q[:,0]);E=float(a@q[:,4])
    return q,dict(steps=steps,minT=minT,min_sigma=mins,peak_speed=peak,mass_relative=(mass-mass0)/mass0,heat_J=Q,energy_relative_residual=(E-E0-Q)/E0)
