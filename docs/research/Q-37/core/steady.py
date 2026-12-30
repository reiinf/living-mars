"""Gradient-wind exact smooth thermal Euler oracle, 1/3/10 sols.
One trajectory per grid, sampled at the requested boundaries.
"""
from thermo import *
import json,sys,time
R=3389500.; O=7.088e-5; T=210.; SOL=88775.; U=20.; S=636/3.71;p=Parameters(rotation=O)
def metrics(q,out,m,z,p):
    s,v,t,_=vars(q,p,z);ss,u,tt,_=vars(out,p,z);a=m.area
    def norm(x):return np.sqrt(np.dot(a,x*x)/a.sum())
    def Jw(q):return np.sum(a*R*np.cross(m.xyz,q[:,1:4])[:,2])
    def J(q):return Jw(q)+np.sum(a*O*R*R*q[:,0]*(1-m.xyz[:,2]**2))
    E=lambda q:float(a@q[:,4])
    K=lambda q:float(a@(np.sum(q[:,1:4]**2,axis=1)/(2*q[:,0])))
    Scol=lambda q: float(a@(vars(q,p,z)[0]*(p.cp*np.log(vars(q,p,z)[2]/T)-p.R*np.log(vars(q,p,z)[0]/S))))
    return dict(entropy_change_JkgK=(Scol(out)-Scol(q))/float(a@s),wind_rms=float(norm(np.linalg.norm(u-v,axis=1))),
       sigma_relative_rms=float(norm((ss-s)/s)),temperature_rms=float(norm(tt-t)),
       absolute_J_error=float((J(out)-J(q))/J(q)),wind_J_error=float((Jw(out)-Jw(q))/Jw(q)),
       total_E_error=float((E(out)-E(q))/E(q)),kinetic_energy_error=float((K(out)-K(q))/K(q)),
       mass_error=float(np.dot(a,out[:,0]-q[:,0])/np.dot(a,q[:,0])))
def run_level(level,stops=(1,3,10),axial=False):
    m=Mesh(level,R);z=np.zeros(m.n);x=m.xyz[:,2]
    A=(U*U+2*O*R*U)/(2*p.R*T)
    s=np.exp(-A*x*x);s*=S*m.area.sum()/(m.area@s)
    v=U*np.cross(np.array([0.,0.,1.]),m.xyz)
    q=state(s,T,m,p,v);out=q.copy();prev=0;steps=0;retries=0;t0=time.perf_counter()
    for stop in stops:
        out,info=run(out,z,m,p,(stop-prev)*SOL,axial=axial);steps+=info['steps'];retries+=info['retries']
        yield dict(cells=m.n,sols=stop,axial=axial,**metrics(q,out,m,z,p),steps=steps,retries=retries,
                   minT=info['minT'],min_sigma=info['min_sigma'],wall_s=time.perf_counter()-t0)
        prev=stop
if __name__=='__main__':
    axial="--axial" in sys.argv
    levels=[int(a) for a in sys.argv[1:] if a not in ("--axial","--short")] or [1,2,3]
    stops=(1,3) if "--short" in sys.argv else (1,3,10)
    for level in levels:
        for result in run_level(level,stops=stops,axial=axial):
            print(json.dumps(result),flush=True)
