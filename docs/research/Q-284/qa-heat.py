"""Independent metamorphic checks for Q282 equal-mass mixing on exact source geometry.
No assumption this mixing coefficient is measured. Compare independent closed
relaxation formula and sequential composition; preserve input arrays.
"""
from pathlib import Path
import numpy as np, importlib.util,sys,hashlib,json,math
P=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
spec=importlib.util.spec_from_file_location('q284_q282',P.parent/'Q-282/model.py');x=importlib.util.module_from_spec(spec);sys.modules[spec.name]=x;spec.loader.exec_module(x)
count=0;worst=0.; cases=[]
def ck(v,m):
 global count
 count+=np.size(v)
 if not np.all(v):raise AssertionError(m)
for f in [.1,.25,.5,.75,.9]:
 _,_,_,w,domains,states,sources=x.opening(0,f)
 # Create two physical distinct air states by copying archived adjacent Q214
 # columns after historical native steps, not arbitrary negative concentrations.
 qref=np.load(P.parent/'Q-214/shallow-00.npz')
 states[0][0]=qref['Q'][min(5,len(qref['Q'])-1)].copy()
 states[1][0]=qref['Q'][min(15,len(qref['Q'])-1)].copy()
 snap=[[a.copy() for a in s] for s in states]
 for tau in [0.,100.,10000.,math.inf]:
  for dt in [0.,.5,1200.,88775.]:
   result,*_=x.mix(states,domains,w,dt,tau)
   A=np.array([z[0][0,:,:6] for z in states],np.longdouble)
   B=np.array([z[0][0,:,:6] for z in result],np.longdouble)
   M=w[:,None]*A[:,:,0]; s=A/A[:,:,0,None];avg=(M[:,:,None]*s).sum(axis=0)/M.sum(axis=0)[:,None]
   # Difference d(s0-s1)/dt=-d/tau; each finite layer stock is fixed.
   k=1. if dt==0 or math.isinf(tau) else 0. if tau==0 else math.exp(-dt/tau)
   target=(avg[None]+k*(s-avg[None]))*A[:,:,0,None]
   err=np.max(abs(B-target)/np.maximum(1.,abs(target)));worst=max(worst,float(err))
   ck(err<1e-10,'independent relaxation')
   ck(abs(B[:,:,0]-A[:,:,0])<=1.e-12,'mass each tile')
   ck(abs((w[:,None,None]*(B-A)).sum(axis=0))<=2.e-6,'global extensive conservation')
   for a,b in zip(states,snap):
    for c,d in zip(a,b):ck(np.array_equal(c,d),'input immutable')
   if dt>0:
    half,*_=x.mix(states,domains,w,dt/2,tau)
    twice,*_=x.mix(half,domains,w,dt/2,tau)
    C=np.array([z[0][0,:,:6] for z in twice],np.longdouble)
    ck(np.max(abs(B-C)/np.maximum(1.,abs(B)))<1e-10,'semigroup for conservative mixture')
   cases.append({'f':f,'tau':'infinity' if math.isinf(tau) else tau,'dt':dt,'relativeOracleError':float(err)})
result={'status':'PASS','checks':count,'cases':len(cases),'maxRelativeOracleError':worst,'modelSHA':hashlib.sha256((P.parent/'Q-282/model.py').read_bytes()).hexdigest(),'scope':'equal-parcel mixing algebra only, not real weather coefficient/whole-source model'}
(P/'heat-results.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
