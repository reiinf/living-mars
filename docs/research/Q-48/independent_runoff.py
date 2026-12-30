"""Independent two-cell implicit-root and energy checks on actual Q48 runoff."""
import json, math, sys, importlib.util
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('q48_hydrology',P/'runoff'/'model.py')
m=importlib.util.module_from_spec(s);sys.modules[s.name]=m;s.loader.exec_module(m)
rng=np.random.default_rng(20261230);checks=0;worst={}
def check(k,a,b,rtol=3e-9,atol=2e-12):
 global checks
 err=abs(float(a)-float(b));scale=max(abs(float(a)),abs(float(b)),atol)
 assert err<=atol+rtol*scale,(k,a,b,err)
 worst[k]=max(worst.get(k,0),err/scale);checks+=1
# Two reservoirs at unequal areas and arbitrary bed, finite volume/positive pressure head.
for _ in range(240):
 z=rng.uniform(-2,2,2);A=rng.uniform(.2,20,2);v=A*rng.uniform(0,3,2)
 if rng.random()<.25:v[rng.integers(2)]=0
 L=rng.uniform(.4,40);B=rng.uniform(.3,20)
 dt=10**rng.uniform(-1,4)
 p=m.Friction(nu=10**rng.uniform(-6.3,-4.5),n=rng.uniform(.02,.12))
 grid=m.Grid(z[None,:],A[None,:],L,B)
 # Face distance L, width B. Color with actual pair found, independent oracle.
 color=next(x for x in grid.colors if len(x[0]))
 i,j=(0,1) if z[0]+v[0]/A[0]>=z[1]+v[1]/A[1] else (1,0)
 D=(z[i]+v[i]/A[i])-(z[j]+v[j]/A[j])
 H=v[i]/A[i]-max(0,z[j]-z[i])
 x=0.
 if D>0 and H>0 and v[i]>0:
  limit=min(v[i],D/(1/A[i]+1/A[j]),H*A[i])
  def resid(x):
   h=max(0,H-x/A[i]);slope=max(0,D-x*(1/A[i]+1/A[j]))/L
   if h==0 or slope==0:return x
   # Direct root of stated constitutive law, no reuse of implemented speed.
   beta=3*p.nu/h;alpha=p.g*p.n**2/h**(1/3);rhs=p.g*h*slope
   u=brentq(lambda u:alpha*u*u+beta*u-rhs,0,min(rhs/beta,math.sqrt(rhs/alpha)),xtol=1e-14)
   return x-dt*B*h*u
  x=brentq(resid,0,limit,xtol=1e-13)
 vv=v.copy();out=m.face_step(grid,vv,color,dt,p)
 expect=v.copy();expect[i]-=x;expect[j]+=x
 check('pairedIndependentRoot',out['move'],x)
 for k in (0,1):check('cellVolume',vv[k],expect[k],atol=2e-12+v.sum()*1e-11)
 check('waterVolume',vv.sum(),v.sum())
 direct=(np.dot(z,v)+.5*np.dot(v/A,v))-(np.dot(z,vv)+.5*np.dot(vv/A,vv))
 check('potentialEnergyDrop',out['D'],direct,atol=1e-10)
 assert np.min(vv)>=0 and direct>=-1e-10
 if z[j]>z[i] and H<=0:check('unreachedSill',out['move'],0)
# Equal heads despite nonuniform bed, completely dry, and lower head dry uphill.
for z,A,V in (([0,2],[1,1],[3,1]),([0,5],[1,2],[1.,0.]),([0,5],[1,2],[0.,0.])):
 g=m.Grid(np.array(z)[None,:],np.array(A)[None,:],1,1)
 v=np.array(V,dtype=float);o=m.face_step(g,v,next(c for c in g.colors if len(c[0])),100,m.Friction())
 check('lakeRestDryNoOvertop',o['move'],0);assert np.array_equal(v,V)
print(json.dumps(dict(checks=checks,maxRelativeErrors=worst,
 modelSha256=__import__('hashlib').sha256((P/'runoff'/'model.py').read_bytes()).hexdigest()),indent=2))
