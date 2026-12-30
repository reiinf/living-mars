"""Coordinator actual high-domain fallback for one cloudy cell and datum/energy gauge."""
from test import *
import numpy as np,json
m,z,dry,_,_,_=setup(2);T=np.full(m.n,245.)
w=np.zeros(m.n);w[0]=100.;s=dry+w
v=thermo.th.sat_v(T,s,w,p,'ice')
q=state(s,T,w,v,0,m,p,z)
lo,ll=q66.run(q,z,m,p,180.,dtmax=60.)
hi,hh=run(q,z,m,p,180.,dtmax=60.,high=True)
assert np.array_equal(lo,hi) and hh['high_eligible_steps']==0
out=dict(bitwiseQ66=True,steps=hh['steps'],condensedSteps=hh['high_skipped_condensed_steps'],gauge=[])
for zh,href in [(1e5,1e8),(-1e5,-1e8)]:
 pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*zh*a[:,0]+href*a[:,5]
 x,l=run(a,z+zh,m,pg,180.,dtmax=60.,high=True)
 x[:,4]-=p.g*zh*x[:,0]+href*x[:,5]
 dW=float(np.max(abs(x[:,5]-lo[:,5])));du=float(np.max(np.linalg.norm(quantities(x,p,z)[1]-quantities(lo,p,z)[1],axis=1)))
 assert dW<1e-8 and du<1e-8 and l['high_eligible_steps']==0
 out['gauge'].append(dict(heightShift=zh,href=href,maxWater=dW,maxWind=du))
print(json.dumps(out,indent=2,allow_nan=False))
