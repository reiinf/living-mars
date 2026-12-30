"""Independent boundary challenge of finite cold solid/hydrate/ice energy.
Does not interpret conditional stand as actual geographic pore mineral model.
"""
import numpy as np,sys,json,importlib.util,math
from pathlib import Path
from dataclasses import replace
P=Path(__file__).parent
sp=importlib.util.spec_from_file_location('q46_salt_holdout',P/'cold-salt/model.py');q=importlib.util.module_from_spec(sp);sys.modules[sp.name]=q;sp.loader.exec_module(q)
rat=2*.01801528/.05844277;Xh=1/(1+rat)
errs=np.zeros(5);n=0;fail=[];negative=0
for T in [-34.,-21.200001,-21.2,-21.199999,-18.,-10.,-.001,0.]:
 for xi in [0.,1e-12,.232-1e-10,.232,.232+1e-10,.263,Xh-1e-10,Xh,Xh+1e-10,1.]:
  for total in [.01,3.0]:
   w=total*(1-xi);s=total*xi;B=q.Stand(w,s,1250.,Hs=19000,Hh=-900,Cph=125.)
   p=B.phase(T)
   stocks=(p.liquid_water+p.ice+p.hh_water,p.dissolved_salt+p.hh_salt+p.halite)
   energy=(1250.+4180*p.liquid_water+2100*p.ice+850*(p.dissolved_salt+p.halite)+125*p.hh_salt/.05844277)*T-334000*(p.ice+p.hh_water)-19000*(p.halite+p.hh_salt)-900*p.hh_salt/.05844277
   try:o=B.solve(energy)
   except ValueError as ex:fail.append(dict(T=T,saltFraction=xi,total=total,error=str(ex)));continue
   e=max(abs(o[k]-getattr(p,k)) for k in vars(p))
   neg=min(vars(p).values())
   negative=min(negative,neg)
   errs=np.maximum(errs,[abs(stocks[0]-w),abs(stocks[1]-s),abs(p.hh_water-rat*p.hh_salt),abs(o['t']-T),e])
   # actual plateau endpoints may yield indistinguishable T. Phase state comparison
   # targets exact constructed branch within numerical tolerance, no post-clipping.
   n+=1
# Exact constructed eutectic and pure-water latent-energy plateau, independent
# linear complete substance inventory, mass fraction λ path.
for x in [.01,.232,.30,.6,Xh]:
 B=q.Stand(1*(1-x),x,1500.,Hs=-17000,Hh=-1000)
 lo=B.solid();hi=B.high(q.TE);e0=B.energy(q.TE,lo);e1=B.energy(q.TE,hi)
 if e1<=e0:continue
 for f in [.01,.3,.7,.99]:
  Z=B.solve(e0+f*(e1-e0))
  assert abs(Z['t']-q.TE)<1e-10
  for k in vars(lo):assert abs(Z[k]-((1-f)*getattr(lo,k)+f*getattr(hi,k)))<1e-11
  n+=1
print(json.dumps(dict(cases=n+len(fail),accepted=n,rejected=fail,maxErrors=dict(water=float(errs[0]),salt=float(errs[1]),hydrate_water=float(errs[2]),temperatureK=float(errs[3]),phaseMassKg=float(errs[4])),minPhaseMassKg=negative),indent=2))
assert not fail and n==176 and max(errs)<1e-10 and negative>-1e-12
