import numpy as np,json
from model import *
def mass(q,m):return np.sum(q[:,0]*m.area)
def tangent(q,m):return float(np.max(np.abs(np.sum(q[:,1:]*m.xyz,axis=1))))
r={}
for lev in (0,1,2,3):
 m=Mesh(lev); a=m.area.sum(); assert abs(a/(4*np.pi*m.radius**2)-1)<1e-12
 assert np.max(np.abs(np.sum(m.normal*m.mid,axis=1)))<1e-12
 # closed dual adjacency and orientation
 assert np.all(np.bincount(np.r_[m.l,m.r],minlength=m.n)==3)
r['geometry_levels']=4
p=Parameters();m=Mesh(2);z=6000*m.xyz[:,0]-3000*m.xyz[:,2]
q=state(equilibrium(z,m,p,636/p.g));out,info=run(q,z,m,p,88775)
r['topographic_rest']={'max_relative_state':float(np.max(np.abs(out-q))/np.max(q[:,0])),**info}
assert r['topographic_rest']['max_relative_state']<1e-11
q=state(np.full(m.n,636/p.g));out,info=run(q,np.zeros(m.n),m,p,88775)
r['flat_rest']={'max_difference':float(np.max(abs(out-q))),**info}
assert r['flat_rest']['max_difference']<1e-11
# independent mass transport oracle: telescoping on oriented edges
rng=np.random.default_rng(42);errs=[];cas=[]
for i in range(12):
 m=Mesh(i%3);z=rng.uniform(-5000,7000,m.n);p=Parameters(temperature=float(rng.uniform(150,300)),rotation=float(rng.uniform(0,7.088e-5)),drag=0.)
 v=rng.normal(size=(m.n,3))*20;v-=np.sum(v*m.xyz,axis=1)[:,None]*m.xyz
 q=state(rng.uniform(100,300,m.n),v);dt=dt_bound(q,m,p);nxt,F=step(q,z,m,p,dt)
 rhs=q[:,0]*m.area
 np.add.at(rhs,m.l,-dt*F*m.length);np.add.at(rhs,m.r,dt*F*m.length)
 err=np.max(abs(rhs-nxt[:,0]*m.area))/np.max(abs(rhs));errs.append(float(err))
 cas.append(float(abs(mass(q,m)-mass(nxt,m))/mass(q,m)))
 assert err<1e-13 and cas[-1]<1e-13 and tangent(nxt,m)<1e-8
r['random_face_controls']={'count':12,'max_relative_local_mass_error':max(errs),'max_global_mass_error':max(cas)}
# independent analytic l=1 linear acoustic mode: sigma'=A x cos(wt)
# tangent u= -c² A grad(x) sin(wt)/w ; gradient x=(e_x-x*r)/R
p=Parameters(rotation=0,drag=0);w=np.sqrt(2*p.cs2)/3389500
amp=1e-5;s=170.;t=.6/w;conv=[]
for lev in (1,2,3,4):
 m=Mesh(lev);z=np.zeros(m.n);x=m.xyz[:,0];q=state(s*(1+amp*x))
 out,info=run(q,z,m,p,t)
 exact=amp*x*np.cos(w*t)
 vel=-p.cs2*amp*np.sin(w*t)/(w*m.radius)*(np.array([1.,0,0])-x[:,None]*m.xyz)
 e=np.sum(m.area*np.abs((out[:,0]/s-1)-exact))/np.sum(m.area*np.abs(exact))
 ev=np.sum(m.area*np.linalg.norm(out[:,1:]/out[:,0,None]-vel,axis=1))/np.sum(m.area*np.linalg.norm(vel,axis=1))
 conv.append({'level':lev,'cells':m.n,'density_relative_L1':float(e),'velocity_relative_L1':float(ev),'steps':info['steps']})
 assert np.isfinite(e+ev)
r['linear_degree1']=conv
assert conv[-1]['density_relative_L1']<conv[0]['density_relative_L1'] and conv[-1]['velocity_relative_L1']<conv[0]['velocity_relative_L1']
print(json.dumps(r,indent=2))
