from run import *
rng=np.random.default_rng(39); checks=[]
for i in range(24):
 m=Mesh(i%3); pp=Parameters(temperature=float(rng.uniform(150,300)),rotation=float(rng.uniform(0,7.088e-5)),drag=0.)
 z=rng.uniform(-6000.,8000.,m.n);v=rng.normal(size=(m.n,3))*20;v-=np.sum(v*m.xyz,axis=1)[:,None]*m.xyz
 q=state(rng.uniform(100,300,m.n),v);out,info=run(q,z,m,pp,3600)
 err=float(abs(np.dot(m.area,out[:,0]-q[:,0]))/np.dot(m.area,q[:,0]));tang=float(np.max(abs(np.sum(out[:,1:]*m.xyz,axis=1))))
 checks.append((err,tang,info['min_sigma'],info['energy_change'],info['retries']))
 assert err<1e-12 and tang<1e-7 and info['min_sigma']>0
# reversing pressure anomaly from rest must reverse a signed projection at sufficiently small amplitude
m=Mesh(2); z=np.zeros(m.n);x=m.xyz[:,0];ex=np.array([1.,0,0])-x[:,None]*m.xyz
vals=[]
for amp in (.025,-.025,0):
 q=state(S*(1+amp*x));out,info=run(q,z,m,p,7200.)
 vals.append(float(np.dot(m.area,np.sum(out[:,1:]/out[:,0,None]*ex,axis=1))/m.area.sum()))
assert vals[0]<0 and vals[1]>0 and abs(vals[2])<1e-11
print(json.dumps(dict(random_count=len(checks),mass_max=max(c[0] for c in checks),radial_max=max(c[1] for c in checks),min_sigma=min(c[2] for c in checks),min_energy_change=min(c[3] for c in checks),max_energy_change=max(c[3] for c in checks),total_retries=sum(c[4] for c in checks),reverse_signed=vals),indent=2))
