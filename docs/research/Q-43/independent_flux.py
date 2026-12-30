"""Coordinator holdout: direct conservative face ledger and independent energy reference perturbation.
Predetermined synthetic random states; not geography or observational validation.
"""
from pathlib import Path
import importlib.util,sys,json
from dataclasses import replace
import numpy as np
P=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('q43_active_holdout',P/'active/core.py')
q=importlib.util.module_from_spec(sp);sys.modules[sp.name]=q;sp.loader.exec_module(q)
rng=np.random.default_rng(20261230)
maxerr=0.;gauge=0.;close=0.;attempts=[];fail=[]
for level,count in [(1,40),(2,20),(3,5)]:
 m=q.Mesh(level);p=q.Parameters()
 for k in range(count):
  n=m.n
  s=rng.uniform(120,240,n);T=rng.uniform(178,235,n)
  f=rng.uniform(1e-8,3e-3,n);vfrac=rng.uniform(.02,.98,n)
  if k%4==0:f[rng.random(n)<.3]=0.
  if k%4==1:vfrac[rng.random(n)<.3]=0.
  if k%4==2:vfrac[rng.random(n)<.3]=1.
  u=rng.normal(size=(n,3))*6;u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
  x=q.state(s,T,f*s,vfrac*f*s,m,p,u)
  rec=q.Reconstruction(m,high=True);g=replace(p,href=-4.5e6)
  xx=x.copy();xx[:,4]+=g.href*xx[:,5]
  rhs,flux,cl=rec.calc(x,p);source=rec.j_source.copy();r2,f2,_=rec.calc(xx,g)
  # Longdouble accumulator independent of mesh.accumulate.
  y=np.zeros((n,7),dtype=np.longdouble)
  for l,r,z in zip(m.l,m.r,flux):
   y[l]-=z;y[r]+=z
  y/=m.area[:,None]
  c=np.sqrt(1-m.xyz[:,2]**2);east=np.column_stack((-m.xyz[:,1]/c,m.xyz[:,0]/c,np.zeros(n)))
  dJ=(rhs[:,1:4]*east).sum(axis=1)*m.radius*c+p.rotation*m.radius**2*c*c*rhs[:,0]
  book=np.column_stack((rhs[:,0],rhs[:,4],rhs[:,5],rhs[:,6],dJ-source,rhs[:,0]-rhs[:,5],rhs[:,5]-rhs[:,6]))
  scale=max(1.,np.max(abs(y)))
  e=float(np.max(abs(book-y))/scale);maxerr=max(maxerr,e)
  # Per-component scale, so huge E and J never hide species errors.
  ec=np.max(abs(book-y),axis=0)/np.maximum(1.,np.max(abs(y),axis=0));close=max(close,float(ec.max()))
  expect=f2.copy();expect[:,1]-=g.href*f2[:,2]
  rg=r2.copy();rg[:,4]-=g.href*rg[:,5]
  fg=float(np.max(abs(expect-flux)/np.maximum(1,abs(flux))))
  qg=float(np.max(abs(rg-rhs)/np.maximum(1,abs(rhs))))
  gauge=max(gauge,fg,qg)
  try:
   nxt,info=q.run(x,m,p,0.2,active=False,high=True,dtmax=0.2)
   vals={k:info[k] for k in ('total_relative','dry_relative','water_relative','energy_relative_residual','axial_characteristic_relative_residual')}
   if max(abs(x) for x in vals.values())>1e-10:raise AssertionError(vals)
   attempts.append(dict(cells=n,k=k,steps=info['steps'],retries=info['retries'],maxBudget=max(abs(z) for z in vals.values()),fluxLedger=float(ec.max())))
  except Exception as ex:
   fail.append(dict(cells=n,k=k,reason=type(ex).__name__+': '+str(ex)))
 print('done',m.n,'cumulative accepted',len(attempts),'failed',len(fail),flush=True,file=sys.stderr)
print(json.dumps(dict(seed=20261230,cases=len(attempts)+len(fail),accepted=len(attempts),fail=fail,maxGlobalScaleLedger=maxerr,maxComponentScaleLedger=close,maxGaugeFaceOrRhs=gauge,details=attempts),indent=2))
