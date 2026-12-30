"""Initial-operator attribution: derivatives of wind and absolute axial angular momentum.
Not an exact discrete angular momentum conservation proof."""
from baselines import *
import inspect,textwrap
src=textwrap.dedent(inspect.getsource(Reconstruction.calc))
def at(l,limited):
 m=Mesh(l,R);z=np.zeros(m.n);q=state(S*np.exp(-a*m.xyz[:,2]**2)/zmean,U*np.cross([0,0,1],m.xyz))
 rec=Reconstruction(m)
 env=dict(np=np,transport=transport)
 def rhs(sm,sv):
  code=src.replace('lam*(b-a)',str(sm)+'*lam*(b-a)').replace(' -diff',' -'+str(sv)+'*diff').replace('-diff)', '-'+str(sv)+'*diff)')
  exec(code,env);return env['calc'](rec,q,z,p,limited)
 x=rhs(1,1);y=rhs(0,0);mass=rhs(1,0)-y;mom=rhs(0,1)-y
 rotation=np.zeros_like(q);rotation[:,1:]=-2*p.rotation*m.xyz[:,2,None]*np.cross(m.xyz,q[:,1:])
 J0=np.sum(m.area*R*np.cross(m.xyz,q[:,1:])[:,2]); planetary0=np.sum(m.area*O*R*R*q[:,0]*(1-m.xyz[:,2]**2))
 def rate(d):
  wind=np.sum(m.area*R*np.cross(m.xyz,d[:,1:])[:,2]);planet=np.sum(m.area*O*R*R*d[:,0]*(1-m.xyz[:,2]**2))
  return dict(wind_frac_per_sol=wind/J0*SOL,absolute_frac_per_sol=(planet+wind)/(planetary0+J0)*SOL)
 return dict(cells=m.n,limited=limited,full=rate(x+rotation),central=rate(y+rotation),mass_diffusion=rate(mass),momentum_diffusion=rate(mom),rotation=rate(rotation),decomp_defect=float(np.max(abs(x-y-mom-mass))))
print(json.dumps([at(l,lim) for l in (2,3,4) for lim in (True,False)],indent=2))
