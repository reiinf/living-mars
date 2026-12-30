"""Independent per-cell transfer oracle of joined source, including mass carried with momentum.
Synthetic finite inventories and random signs, no model-region assignment.
"""
import numpy as np, importlib.util,sys,json
from pathlib import Path
P=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('q43_source_holdout',P/'coupled/model.py');q=importlib.util.module_from_spec(sp);sys.modules[sp.name]=q;sp.loader.exec_module(q)
rng=np.random.default_rng(20261230);p=q.Parameters();m=q.Mesh(1);N=m.n
mx=np.zeros(6);ns=0;subl=dep=sett=0;rejected=[]
for n in range(32):
 s=rng.uniform(100,300,N);T=rng.uniform(185,221,N);W=rng.uniform(.0001,.05,N)
 if n%4==0:W[rng.random(N)<.3]=0.
 vfrac=rng.uniform(0,1,N); u=rng.normal(size=(N,3))*17
 u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
 a=q.phase(q.state(s+W,T,W,W*vfrac,m,p,u),p)
 fw=rng.uniform(0,.1,N);fw[rng.random(N)<.2]=0
 g=q.initial_surface(fw,rng.uniform(182,224,N),rng.uniform(185,215,N),m,p,4e4,2e5)
 dt=1.5+3*rng.random()
 try:b,h,f=q.exchange(a,g,m,p,dt,4e4,2e5,1e-8,1e-5)
 except ValueError as ex:rejected.append(str(ex));continue
 # Compare only the actual finite source step, independent from its inventory helper.
 z=lambda a:np.column_stack((a[:,0]-a[:,5],a[:,5]))
 initial=z(a);end=z(b)
 # absolute J in rotating frame with separately accounted solid torque.
 def ax(a,s):
  x,y=m.xyz[:,0],m.xyz[:,1]
  return m.radius*(x*a[:,2]-y*a[:,1])+p.rotation*m.radius**2*(x*x+y*y)*(a[:,0]+s[:,0])+s[:,3]
 err=np.stack((end[:,0]-initial[:,0],end[:,1]+h[:,0]-initial[:,1]-g[:,0],
               b[:,4]+h[:,1]+h[:,2]-a[:,4]-g[:,1]-g[:,2],
               ax(b,h)-ax(a,g),
               a[:,5]-b[:,5]-f['settled']-f['deposited']+f['sublimed'],
               h[:,0]-g[:,0]-f['settled']-f['deposited']+f['sublimed']),axis=1)
 scales=np.column_stack((initial[:,0],np.maximum(1,initial[:,1]+g[:,0]),np.abs(a[:,4]+g[:,1]+g[:,2]),np.maximum(1,np.abs(ax(a,g))),np.ones(N),np.ones(N)))
 mx=np.maximum(mx,np.max(abs(err)/scales,axis=0))
 ns+=1;subl+=int(np.sum(f['sublimed']>0));dep+=int(np.sum(f['deposited']>0));sett+=int(np.sum(f['settled']>0))
print(json.dumps(dict(seed=20261230,cases=ns,rejected=rejected,cellSteps=ns*N,
  perCellSublimation=subl,perCellDeposition=dep,perCellSettling=sett,
  quantities=['dry','water','rotating_energy','absolute_axial','air_water_flux','surface_water_flux'],
  maxNormalizedResidual=mx.tolist()),indent=2))
assert max(mx)<2e-12
