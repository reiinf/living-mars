"""Held-out random smooth tests for optional local dissipative term; not a proof."""
from pathlib import Path
import math,sys,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'core'))
import balanced as b
rng=np.random.default_rng(20261231)
p=b.Parameters();m=b.Mesh(1,3389500.);z=np.zeros(m.n);x=m.xyz;A=m.area
stats=[];negative={};roundoff=1e-10
for i in range(96):
 U=rng.uniform(-35,35);T=rng.uniform(185,230);q=b.equilibrium(m,p,U,T)
 scale=10**rng.uniform(-4,-.5)
 sig,u,TT,_=b.vars(q,p,z);a=rng.normal(size=3);v=rng.normal(size=3);c=rng.normal(size=3)
 q=b.state(sig*np.exp(scale*.08*(x@a)),TT+scale*8*(x@c),m,p,u+scale*8*(np.cross(v,x)+np.cross(np.cross(c,x),x)))
 s0,_,T0,_=b.vars(q,p,z);mass=A@s0
 for beta in (0.,.025):
  o,info=b.run(q,z,m,p,3600.,entropy_viscosity=beta)
  ss,_,Ta,_=b.vars(o,p,z);sd=ss-s0
  cell=sd*(p.cp*np.log(T0/210)-p.R*np.log(s0/(636/3.71)))+ss*(p.cp*np.log1p((Ta-T0)/T0)-p.R*np.log1p(sd/s0))
  ds=math.fsum((A*cell).tolist())/mass
  row={'i':i,'U':U,'T':T,'scale':scale,'beta':beta,'ds':ds,'mass':info['mass_relative'],'E':info['energy_relative_residual'],'J':info['axial_relative_residual']}
  stats.append(row)
summary={}
for beta in (0.,.025):
 a=[r for r in stats if r['beta']==beta];fails=[r for r in a if r['ds']<-roundoff]
 summary[str(beta)]={'cases':len(a),'entropy_decrease_count':len(fails),'min_entropy_delta':min(r['ds'] for r in a),'max_mass':max(abs(r['mass']) for r in a),'max_E':max(abs(r['E']) for r in a),'max_J':max(abs(r['J']) for r in a),'negative_cases':fails}
print(json.dumps({'seed':20261231,'threshold_J_per_kg_K':roundoff,'mesh':m.n,'horizon_s':3600,'summary':summary},indent=2))
