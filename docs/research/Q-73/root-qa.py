"""Independent coordinator test: finite flat sphere perturbation, guards and axial limitation."""
import experiment as m,numpy as np,json
mesh,z,s,T,u=m.setup(2)
M=mesh.area@s
z=np.zeros(mesh.n)
s=np.broadcast_to(M/mesh.area.sum(),s.shape).copy()
rng=np.random.default_rng(73)
s[:,0]*=1+.003*rng.normal(size=mesh.n)
s[:,0]*=M[0]/(mesh.area@s[:,0])
r,a,b=m.run(mesh,z,s,T,u,1200.,50.)
assert r['peakWind']>1e-4 and max(r['residuals'][k] for k in ('mass','energy','layer_energy'))<1e-12
assert r['angularContributions'][1]==0. and r['angularContributions'][2]==0.
# Nonzero summed internal pressure torque on flat sphere demonstrates limitation.
assert abs(r['angularContributions'][0])>1e12
guards=0
for f in [lambda:m.setup(1),lambda:m.setup(2,eps=np.nan),lambda:m.setup(2,eps=.3),lambda:m.setup(2,layer=3),lambda:m.run(mesh,z,s,T,u,-1,50),lambda:m.run(mesh,z,s,T,u,10,np.nan),lambda:m.step(s,T,u,z,mesh,1e8),lambda:m.step(s,T,u,z,mesh,0)]:
 try:f()
 except ValueError:guards+=1
 else:raise AssertionError('guard failed')
print(json.dumps(dict(flatPerturbation=r,guards=guards),indent=2,allow_nan=False))
