"""Analytic controls independent of the Q33 solvers, no future or live IX state."""
import sys
from pathlib import Path
import numpy as np
import json
from scipy.special import erf
B=Path(__file__).resolve().parent
sys.path.insert(0,str(B.parent/'sphere'))
from model import Mesh,Parameters,state,run
sys.path.insert(0,str(B.parent/'tracer'))
from shared import advect
R=3389500.; OMEGA=7.088e-5; T=210.; C2=188.92*T; SOL=88775.
U=20.; S=636/3.71
a=(U*U+2*OMEGA*R*U)/(2*C2)
# exact area average of exp(-a z²), z=sinφ uniform on [-1,1]
zmean=np.sqrt(np.pi)*erf(np.sqrt(a))/(2*np.sqrt(a))
def weighted(x,area):return np.sum(x*area)/np.sum(area)
def norm(x,area):return np.sqrt(weighted(x*x,area))
def steady(level,seconds):
    m=Mesh(level,R); r=m.xyz; area=m.area
    # compare same point-sampled initial state: not exact cell averages
    mass=S*np.exp(-a*r[:,2]**2)/zmean
    vel=U*np.cross(np.array([0.,0.,1.]),r)
    q=state(mass,vel); p=Parameters(temperature=T,rotation=OMEGA,drag=0.)
    qout,info=run(q,np.zeros(m.n),m,p,seconds)
    uout=qout[:,1:]/qout[:,0,None]
    def J(q):
        # absolute axial angular momentum for uniform radius: R*(r × momentum)_z+ΩR²σcos²φ
        return float(np.sum(area*(R*np.cross(r,q[:,1:])[:,2]+OMEGA*R*R*q[:,0]*(1-r[:,2]**2))))
    def Jwind(q): return float(np.sum(area*R*np.cross(r,q[:,1:])[:,2]))
    mer=np.array([0.,0.,1.])-r[:,2,None]*r
    mer=mer/np.maximum(np.linalg.norm(mer,axis=1)[:,None],1e-14)
    return dict(level=level,cells=m.n,seconds=seconds,steps=info['steps'],
      rms_relative_sigma=norm((qout[:,0]-mass)/mass,area),
      rms_vector_velocity=norm(np.linalg.norm(uout-vel,axis=1),area),
      rms_meridional_velocity=norm(np.sum(uout*mer,axis=1),area),
      mass_change=float(np.sum((qout[:,0]-mass)*area)/np.sum(mass*area)),
      axial_J_relative_change=(J(qout)-J(q))/J(q),
      induced_wind_J_relative_change=(Jwind(qout)-Jwind(q))/Jwind(q),
      quadrature_mass_error=weighted(mass,area)/S-1.)
def exact_tracer(level):
    m=Mesh(level,R); r=m.xyz; area=m.area; l,ridx=m.l,m.r
    axis=np.array([0.,1.,0.]); omega=U/R
    # exact integrated normal flux kg/s along great circle: midpoint * 2R*sin(theta/2)
    F=S*U*(2*R*np.sin(m.length/(2*R)))*np.sum(np.cross(axis,m.mid)*m.normal,axis=1)
    div=m.accumulate(-F,F)
    # constant dry density, linear dipole is smooth and crosses geographic poles
    m0=S*area; ext=np.array([.5+.25*r[:,0],np.full(m.n,.5)])*m0
    start=ext.sum(axis=1)
    # quarter-turn; use fixed CFL relative to exact prescribed flux
    out=np.bincount(np.where(F>=0,l,ridx),np.abs(F),minlength=m.n)
    dtmax=.45*np.min(m0[out>0]/out[out>0]); duration=np.pi/(2*omega); t=0.; steps=0
    while t<duration:
        dt=min(dtmax,duration-t)
        ext=advect(m0,m0+dt*div,F,dt,l,ridx,ext)
        t+=dt;steps+=1
    # inverse rotation about y has x' = cos(a)x - sin(a)z; at π/2 x'=-z
    true=.5-.25*r[:,2]
    return dict(level=level,cells=m.n,steps=steps,divergence_relative=float(np.max(np.abs(div))/np.max(np.abs(F))),
      uniform_error=float(np.max(np.abs(ext[1]/m0-.5))),
      tracer_mass_relative_error=float((ext[0].sum()-start[0])/start[0]),
      rms_mixing_ratio_error=float(norm(ext[0]/m0-true,area)),
      min_mixing_ratio=float(np.min(ext[0]/m0)),max_mixing_ratio=float(np.max(ext[0]/m0)))
if __name__=='__main__':
    data=dict(parameters=dict(radius=R,rotation=OMEGA,T=T,c2=C2,U=U,mean_sigma=S,pole_equator_ratio=np.exp(-a)),
      steady=[steady(l,SOL) for l in [1,2,3,4]],
      tracer=[exact_tracer(l) for l in [1,2,3,4]])
    print(json.dumps(data,indent=2))
