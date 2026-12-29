import json
from transport import *
rng=np.random.default_rng(20261230)
max_div=max_mass=max_uniform=max_e=max_w=0.; cases=0
for n,m in [(6,12),(18,36),(36,72),(72,144)]:
 for p in (636.,13000.):
  for u,v in [(0,0),(10,0),(-10,0),(10,4),(-10,4),(0,7)]:
   g=Grid(n,m,p,u,v)
   # net dry mass flux matches independent face divergence formula
   div=g.east-np.roll(g.east,1,axis=1)+g.north[1:]-g.north[:-1]
   scale=max(1.,np.max(np.abs(g.east)),np.max(np.abs(g.north)))
   max_div=max(max_div,float(np.max(abs(div))/scale))
   assert abs(np.sum(g.mass)/(4*np.pi*R**2*p/G)-1)<1e-14
   x=rng.random((n,m));a,k=g.run(np.stack([x,np.ones_like(x)]),88775)
   max_mass=max(max_mass,abs(float(np.sum((a[0]-x)*g.mass)/np.sum(x*g.mass))))
   max_uniform=max(max_uniform,float(np.max(abs(a[1]-1))))
   assert a[0].min()>=x.min()-1e-12 and a[0].max()<=x.max()+1e-12
   if np.isfinite(g.dtmax):
    try:g.step(x,g.dtmax*1.01)
    except ValueError:pass
    else:raise AssertionError('CFL gate')
   cases+=1
# Independently enumerate each face once, transferring both conserved
# extensives (water mass and sensible+latent enthalpy) by the same dry mass.
g=Grid(18,36,636.,10,4)
x=np.stack([rng.uniform(1e-7,1e-4,g.mass.shape),rng.uniform(150000,160000,g.mass.shape)])
dt=.7*g.dtmax
ext=x*g.mass; expected=ext.copy()
for j in range(g.ny):
 for i in range(g.nx):
  ni=(i+1)%g.nx; F=g.east[j,i]; amount=dt*F*(x[:,j,i] if F>=0 else x[:,j,ni])
  expected[:,j,i]-=amount;expected[:,j,ni]+=amount
  if j+1<g.ny:
   F=g.north[j+1,i];amount=dt*F*(x[:,j,i] if F>=0 else x[:,j+1,i])
   expected[:,j,i]-=amount;expected[:,j+1,i]+=amount
measured=g.step(x,dt)*g.mass
face_rel=float(np.max(abs(measured-expected)/np.maximum(abs(expected),1e-20)))
assert face_rel<1e-13,face_rel
# Exact rotation displacement for longitude-centroid of plume: dx=omega*t.
g=Grid(36,72,636.,10);lon=g.lonc[None,:]
x=np.broadcast_to(np.exp(5*np.cos(lon-.6)),g.mass.shape).copy()
a,_=g.run(x,88775.)
dx=(centroid(g,a)-centroid(g,x)+180)%360-180
assert abs(dx-10*88775/R*180/np.pi)<.05
# Spatial convergence of a smooth analytic rotating Fourier mode at common time.
# Use a true cell-average for each longitude sinusoid (and uniform latitude).
errors=[]
for n,m in [(18,36),(36,72),(72,144),(144,288)]:
 g=Grid(n,m,636.,10);x=np.broadcast_to(1+.5*np.sinc(1/m)*np.cos(g.lonc)[None,:],g.mass.shape)
 y,_=g.run(x,88775.,cfl=.4)
 exact=np.broadcast_to(1+.5*np.sinc(1/m)*np.cos(g.lonc-10*88775/R)[None,:],g.mass.shape)
 errors.append(float(np.sum(abs(y-exact)*g.mass)/np.sum(g.mass)))
assert all(a>b for a,b in zip(errors,errors[1:])),errors
# Independent scalar bisection oracle with scipy brentq; 300 mixed cold cases.
from scipy.optimize import brentq
for T0,w,p in zip(rng.uniform(180,235,300),10**rng.uniform(-7,-3,300),rng.choice([636.,13000.],300)):
 h=CP*T0+LS*w;T,v,ic=equilibrium(np.array(w),np.array(h),float(p))
 rt=brentq(lambda t:CP*t+LS*min(w,qsat(t,p))-h,T0-1e-10,h/CP+1e-10,xtol=1e-11)
 max_e=max(max_e,abs(float(T-rt)))
 max_w=max(max_w,abs(float(v+ic-w)))
 assert T>=T0-1e-9 and v<=w and ic>=0
# closed exchange exported ledger and all water conserved, distinct controls.
for p in (636.,13000.):
 g=Grid(36,72,p,10)
 w=np.full(g.mass.shape,.01/(p/G));h=CP*np.full(g.mass.shape,210.)+LS*w
 for flux in (0.,40.):
  a,b,loss,n=cooling_run(g,w,h,88775.,flux)
  assert abs(np.sum((a-w)*g.mass)/np.sum(w*g.mass))<1e-12
  assert abs((np.sum((b-h)*g.mass)+loss)/np.sum(h*g.mass))<1e-12
  assert loss>=0 and (loss==0 if flux==0 else True)
assert max_div<1e-14 and max_uniform<1e-13 and max_mass<1e-13 and max_e<1e-8 and max_w<1e-13
print(json.dumps(dict(grid_cases=cases,phase_oracle_cases=300,max_relative_face_divergence=max_div,max_relative_tracer_mass_error=max_mass,max_uniform_error=max_uniform,rotation_expected_deg=10*88775/R*180/np.pi,rotation_measured_deg=dx,max_temperature_oracle_error_K=max_e,max_water_partition_error=max_w,cooling_cases=4,rotation_cell_average_L1_errors=errors,independent_joint_face_checks=18*36+17*36,independent_joint_face_max_relative_error=face_rel),indent=2))
