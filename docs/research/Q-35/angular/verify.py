from run import *
from dataclasses import replace
def report(q,z,m,p,sec):
 out,info=run(q,z,m,p,sec)
 J=info['J0']
 return dict(maxspeed=float(np.max(np.linalg.norm(out[:,1:]/out[:,0,None],axis=1))),mass=float(np.sum(m.area*(out[:,0]-q[:,0]))/np.sum(m.area*q[:,0])),min_sigma=float(out[:,0].min()),rel_torque_residual=info['angular_residual']/max(abs(J),1.),energy_relative_change=info['energy_relative_change'])
rng=np.random.default_rng(625)
results={}
m=Mesh(2);p=Parameters(drag=0.);z=6000*m.xyz[:,0]-3000*m.xyz[:,2]
for name,h in [('flat',np.zeros(m.n)),('terrain',z)]:
 q=state(equilibrium(h,m,p,S)); results[name]=report(q,h,m,p,SOL)
 assert results[name]['maxspeed']<1e-8
# Opposed pressure gradients initially at rest; tangential motion signed.
for sign in [-1,1]:
 q=state(S*(1+sign*.025*m.xyz[:,0]));out,info=run(q,np.zeros(m.n),m,p,SOL/8)
 gx=np.array([1.,0.,0.])-m.xyz[:,0,None]*m.xyz
 results[str(sign)]=dict(proj=float(np.sum(m.area*np.sum(out[:,1:]/out[:,0,None]*gx,axis=1))/m.area.sum()),**report(q,np.zeros(m.n),m,p,SOL/8))
# Energy test: same exact steady profile, duration and grids, refine CFL only.
rr=[]
for lev in (1,2,3):
 m=Mesh(lev);r=m.xyz;A=m.area;s=S*np.exp(-a*r[:,2]**2)/zmean; vel=U*np.cross([0.,0.,1.],r); q=state(s,vel);z=np.zeros(m.n)
 for cfl in (.35,.175,.0875):
  p=Parameters(drag=0.,shear_aware=True,cfl=cfl)
  out,info=run(q,z,m,p,SOL)
  eq=state(np.full(m.n,np.sum(A*s)/A.sum()))
  e0=energy(q,z,m,p); e1=energy(out,z,m,p); ee=energy(eq,z,m,p)
  rr.append(dict(cells=m.n,cfl=cfl,relative_energy=(e1-e0)/e0,relative_available_energy=(e1-e0)/(e0-ee),rms_wind=float(np.sqrt(np.sum(A*np.sum((out[:,1:]/out[:,0,None]-vel)**2,axis=1))/A.sum()))))
results['energy_refinement']=rr
results['random']=[]
for i in range(12):
 m=Mesh(1+i%2);p=Parameters(drag=.00002 if i%2 else 0.,shear_aware=bool(i%2))
 z=rng.uniform(-3000,6000,m.n);s=rng.uniform(100,300,m.n);v=rng.uniform(-20,20,(m.n,3));v-=np.sum(v*m.xyz,axis=1)[:,None]*m.xyz
 results['random'].append(report(state(s,v),z,m,p,3600.))
assert max(abs(i['rel_torque_residual']) for i in results['random'])<1e-12
print(json.dumps(results,indent=2))
