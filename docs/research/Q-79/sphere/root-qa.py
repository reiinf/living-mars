"""Coordinator actual local high correction with one heldout cloud."""
from test import *
import numpy as np,json
m,z,dry,_,_,_=setup(2);x,y,zz=m.xyz.T;T=np.full(m.n,245.)
w=.0005*dry*(y>0);w[117]=100.;s=dry+w
v=np.minimum(w,thermo.th.sat_v(T,s,w,p,'ice'))
q=state(s,T,w,v,0,m,p,z)
lo,ll=q66.run(q,z,m,p,180.,dtmax=60.)
hi,hh=run(q,z,m,p,180.,dtmax=60.,high=True)
assert not np.array_equal(lo,hi)
# Some, but not every, physical edge receives high.
stats=dict(eligible=0,blocked=0,zeroViolation=0)
def cb(**r):
 ew=r['edge_weight'];stats['eligible']+=int((ew>0).sum());stats['blocked']+=int((ew==0).sum());stats['zeroViolation']+=int(np.sum(np.any(r['flux'][ew==0]!=r['low_flux'][ew==0],axis=1)))
assert np.array_equal(hi,run(q,z,m,p,180.,dtmax=60.,high=True,on_flux=cb)[0])
assert stats['eligible']>0 and stats['blocked']>0 and stats['zeroViolation']==0
out=dict(stats=stats,ledger=hh,gauge=[])
for zh,href in [(1e5,1e8),(-1e5,-1e8)]:
 pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*zh*a[:,0]+href*a[:,5];rr,l=run(a,z+zh,m,pg,180.,dtmax=60.,high=True);rr[:,4]-=p.g*zh*rr[:,0]+href*rr[:,5]
 dw=float(np.max(abs(rr[:,5]-hi[:,5])));du=float(np.max(np.linalg.norm(quantities(rr,p,z)[1]-quantities(hi,p,z)[1],axis=1)))
 assert dw<1e-8 and du<1e-8
 out['gauge'].append(dict(heightShift=zh,href=href,maxWater=dw,maxWind=du))
print(json.dumps(out,indent=2,allow_nan=False))
