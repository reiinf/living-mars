"""Final Q72 explicit high-domain checks: saturation boundary, exact gas zeros."""
from test import *
m,z,dry,_,_,_=setup(2);x,y,zz=m.xyz.T;T=np.full(m.n,T0)
# All gas, numerical margin from saturation. No arbitrary ice seed.
pv=thermo.psat(T,'ice')*(1-1e-8);v=pv*p.R*dry/(p.Rv*p.g*dry-pv*(p.Rv-p.R));q=state(dry,T,v,v,0,m,p,z);old,low=q66.run(q,z,m,p,100.,dtmax=100.);new,hi=run(q,z,m,p,100.,dtmax=100.,high=True)
assert hi['high_skipped_saturation_steps']==1 and hi['high_eligible_steps']==0 and np.array_equal(old,new)
emit(dict(test='near_saturation_explicit_low',all_vapour=q60.vapour_only(q),bitwise_Q66=bool(np.array_equal(old,new)),ledger=hi))
# Strictly undersaturated active all-gas front with actual exact-zero W/V.
W=.001*dry*(x>0);q=state(dry,T,W,W,0,m,p,z);ref,ri=run(q,z,m,p,1800.,high=True)
assert ri['high_eligible_steps']==ri['steps'] and ri['high_skipped_condensed_steps']==0
for high in (False,True):
 r,o=runner('strict_gas_exact_zero_front',q,m,p,z,1800.,high=high);o['initial_exact_empty']=int(np.count_nonzero(W==0));o['variance_ratio']=variance(r,m)/variance(q,m);o['min_W']=float(r[:,5].min());emit(o)
for dz,href in [(1e5,2.31234567e6),(-1e5,-7e6)]:
 pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];rr,li=run(a,z+dz,m,pg,1800.,high=True);rr[:,4]-=p.g*dz*rr[:,0]+href*rr[:,5]
 emit(dict(test='strict_gas_zero_gauge',dz=dz,href=href,steps=[ri['steps'],li['steps']],alpha=[ri['mean_alpha'],li['mean_alpha']],eligible=[ri['high_eligible_steps'],li['high_eligible_steps']],max_water=float(np.max(abs(rr[:,5]-ref[:,5]))),max_wind=float(np.max(np.linalg.norm(quantities(rr,p,z)[1]-quantities(ref,p,z)[1],axis=1))),max_T=float(np.max(abs(quantities(rr,p,z)[2]-quantities(ref,p,z)[2])))))
