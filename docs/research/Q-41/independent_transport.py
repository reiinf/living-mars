"""Independent finite-partition and order-invariance challenge on actual sphere, no live use."""
from pathlib import Path
import sys,json,numpy as np
sys.path.insert(0,str(Path(__file__).parent/'transport'))
from fct import Geometry,stage
sys.path.insert(0,str(Path(__file__).parent.parent/'Q-39'/'core'))
from balanced import Mesh
r=np.random.default_rng(20261230);m=Mesh(1,3389500.);g=Geometry(m)
maxima={'partition':0.,'global_component':0.,'local_bounds':0.,'permuted':0.,'zero_species':0.};cases=0;failures=[]
for i in range(220):
 mass=np.exp(r.uniform(-2,5,m.n))
 raw=r.exponential(1,(5,m.n));raw[r.random(raw.shape)<.35]=0
 raw[4]+=0.01
 if i%2:raw[0]=0
 X=raw/raw.sum(axis=0)*mass
 F=r.uniform(-1,1,len(m.l));d=np.where(F>=0,m.l,m.r);out=np.bincount(d,weights=abs(F),minlength=m.n)
 F*=r.uniform(.02,.85)*np.min(mass/np.maximum(out,1e-300))
 target=mass+np.bincount(m.r,weights=F,minlength=m.n)-np.bincount(m.l,weights=F,minlength=m.n)
 c=X/mass;lo=np.minimum(c,np.min(c[:,g.nb],axis=2));hi=np.maximum(c,np.max(c[:,g.nb],axis=2))
 for method in ('fct','center'):
  try:
   Y,s=stage(mass,target,F,1.,X,g,method)
   perm=r.permutation(len(X));Z,_=stage(mass,target,F,1.,X[perm],g,method)
   maxima['partition']=max(maxima['partition'],float(np.max(abs(Y.sum(axis=0)-target)/target)))
   maxima['global_component']=max(maxima['global_component'],float(np.max(abs(Y.sum(axis=1)-X.sum(axis=1))/np.maximum(X.sum(axis=1),1.))))
   maxima['local_bounds']=max(maxima['local_bounds'],float(np.max(np.maximum(lo-Y/target,Y/target-hi))))
   maxima['permuted']=max(maxima['permuted'],float(np.max(abs(Z-Y[perm])/target)))
   if i%2:maxima['zero_species']=max(maxima['zero_species'],float(np.max(abs(Y[0]))))
   cases+=1
  except Exception as e:failures.append({'case':i,'method':method,'error':str(e)})
print(json.dumps({'seed':20261230,'successful':cases,'failures':failures,'maxima':maxima},indent=2))
