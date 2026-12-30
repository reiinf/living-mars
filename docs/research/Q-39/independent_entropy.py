"""Independent root challenge: random smooth near-equilibrium states, closed flat sphere.
This is not a generally entropy-stable proof; finite counterexample is sufficient to refute.
"""
import json,math,sys
from dataclasses import replace
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'core'))
import balanced as b
rng=np.random.default_rng(20261230)
p=b.Parameters();m=b.Mesh(1,3389500.);z=np.zeros(m.n);x=m.xyz;A=m.area
mx={'mass':0.,'energy':0.,'j':0.,'drops':0,'minEntropyDelta_JKkg':0.,'maxEntropyDelta_JKkg':0.};cases=[]
def direct(q,o,p):
 s0,u0,T0,_=b.vars(q,p,z);ss,uu,TT,_=b.vars(o,p,z);mass=A@s0
 sd=ss-s0
 # Algebraically equivalent to delta(S) except subtracting a constant times
 # mass error; this reduces catastrophic cancellation of the global totals.
 cell=sd*(p.cp*np.log(T0/210)-p.R*np.log(s0/(636/3.71)))+ss*(p.cp*np.log1p((TT-T0)/T0)-p.R*np.log1p(sd/s0))
 return math.fsum((A*cell).tolist())/mass
for i in range(48):
 U=rng.uniform(-35,35);T=rng.uniform(185,230);q=b.equilibrium(m,p,U,T)
 scale=10**rng.uniform(-3,0)
 sig,u,TT,_=b.vars(q,p,z)
 a=rng.normal(size=3);v=rng.normal(size=3);c=rng.normal(size=3)
 sig2=sig*np.exp(scale*.08*(x@a));T2=TT+scale*8*(x@c)
 vec=np.cross(v,x)+np.cross(np.cross(c,x),x)
 q=b.state(sig2,T2,m,p,u+scale*8*vec)
 o,info=b.run(q,z,m,p,3600.)
 ds=direct(q,o,p)
 for k,ik in [('mass','mass_relative'),('energy','energy_relative_residual'),('j','axial_relative_residual')]:mx[k]=max(mx[k],abs(info[ik]))
 mx['minEntropyDelta_JKkg']=min(mx['minEntropyDelta_JKkg'],ds);mx['maxEntropyDelta_JKkg']=max(mx['maxEntropyDelta_JKkg'],ds)
 if ds<-1e-10:
  mx['drops']+=1
  refin=[]
  for cfl in (.35,.175,.0875,.04375):
   pp=replace(p,cfl=cfl);out,r=b.run(q,z,m,pp,3600.)
   refin.append({'cfl':cfl,'steps':r['steps'],'entropy_delta_JKkg':direct(q,out,pp),'mass_relative':r['mass_relative'],'energy_relative':r['energy_relative_residual'],'J_relative':r['axial_relative_residual']})
  cases.append({'i':i,'U':U,'T':T,'scale':scale,'entropy':ds,'refinement':refin})
result={'cases':48,'mesh':m.n,'horizon_s':3600,'seed':20261230,'metrics':mx,'entropy_decrease_cases':cases}
print(json.dumps(result,indent=2))
