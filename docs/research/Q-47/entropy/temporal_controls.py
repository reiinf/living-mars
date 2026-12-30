"""Actual nonlinear planar entropy-conservative flux time failure/guard control.
Semidiscrete EC does not imply entropy-stable explicit RK2: use same actual
Q45 EC pair and pressure/EOS, no fake entropy function or injected error."""
import numpy as np,json
from guard import module,ROOT,run,delta,global_bilinear,GuardExhausted,UnsupportedDomain
import planar_zero as pz
import sys
sys.path.insert(0,str(ROOT/'Q-45'/'thermo'))
pl=module('q47_nonlinear_planar_ec',ROOT/'Q-45'/'thermo'/'planar.py')
class Central:
    def __init__(self,m):self.m=m
    def calc(self,q,p,limited=True,work=True):
        m=self.m;F=np.array([pl.flux(q[l],q[r],p,np.array([1.,0.,0.],dtype=np.longdouble)) for l,r in zip(m.l,m.r)],float)
        rhs=np.zeros_like(q);np.add.at(rhs,m.l,-F);np.add.at(rhs,m.r,F);rhs/=m.area[:,None]
        FF=np.column_stack((F[:,0],F[:,4],F[:,5],F[:,6],F[:,2],F[:,0]-F[:,5],F[:,5]-F[:,6]))
        return rhs,FF,0.
p=pz.Parameters(rotation=0.,cfl=.45);m=pz.Mesh(32,dx=50000.);x=np.arange(m.n)*2*np.pi/m.n;s=170*(1+.04*np.sin(x));T=210.*(s/170.)**(.2);u=np.zeros((m.n,3));u[:,0]=15.
q=pz.state(s,T,s*.0002,s*.0002,m,p,u);R=Central(m)
dt0=pz.bound(q,m,p)*.8;mass=global_bilinear(m.area,q[:,0])
def step(q,h):
    a=R.calc(q,p)[0];b=R.calc(q+h*a,p)[0];return .5*(q+(q+h*a)+h*b)
attempts=[]
for k in range(9):
    dt=dt0/2**k;r=step(q,dt)
    attempts.append(dict(dt=dt,delta_entropy_J_kgK=delta(q,r,m.area,mass,pz.entropy_area,p)))
out=dict(operator='actual Q45 EC planar flux (frozen closed)',attempts=attempts)
assert attempts[0]['delta_entropy_J_kgK']<-1e-10
try:
    r,st=run(q,m,p,pz,dt0,high=False,active=False,rec=R,dtmax=dt0)
    out.update(guard='pass',ledger=st,verified_final_delta=delta(q,r,m.area,mass,pz.entropy_area,p))
except (GuardExhausted,UnsupportedDomain) as e:out.update(guard='fail closed',reason=str(e))
# Force valid but impossible acceptance threshold and limit retries; guard must
# terminate boundedly rather than accept or silently alter the extensive state.
try:
    r,st=run(q,m,p,pz,dt0,high=False,active=False,rec=R,dtmax=dt0,tolerance=0.,negative_budget=0.,max_retries=0)
    out['forced_no_retry']='unexpected pass'
except GuardExhausted as e:out['forced_no_retry']=str(e)
print(json.dumps(out,indent=2))
