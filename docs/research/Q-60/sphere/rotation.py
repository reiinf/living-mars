"""Dry rigid reference rotation and exact-zero vapour heldout using actual core."""
from test import *
p=Parameters(Tmin=155,Tmax=310)
for lv,sec in [(1,88775.),(2,88775.)]:
 m=Mesh(lv);x,y,z=m.xyz.T;U=20.;T=210.;A=(.5*U*U+p.rotation*m.radius*U)/(p.R*T);s=170*np.exp(A*(1-z*z));u=U*np.cross([0,0,1.],m.xyz);q=state(s,T,0.,0.,0.,m,p,u)
 for high in (False,True):
  b,bi=old.run(q,m,p,sec,high=high,active=False);r,i=run(q,m,p,sec,high=high,active=False)
  emit(dict(test='dry_rigid_reference',cells=m.n,high=high,seconds=sec,bitwise_Q54=bool(np.array_equal(b,r)),max_Q54_delta=float(np.max(abs(b-r))),max_relative_to_initial=float(np.max(abs(r-q)/np.maximum(1,abs(q)))),max_wind_delta=float(np.max(np.linalg.norm(quantities(r,p)[1]-u,axis=1))),ledger=i))
# Sharp exact-zero wet/dry frozen all-vapour, supported finite T.
m=Mesh(2);x,y,z=m.xyz.T;s=170*(1+.01*y);u=12*np.cross([0,0,1.],m.xyz);W=.025*(x>0);q=state(s,215.,W,W,0.,m,p,u)
for high,guard in [(False,True),(True,False),(True,True)]:
 r,o=run_test('exact_zero_vapour_front',q,m,p,3600.,high=high,active=False,entropy_guard=guard);o['min_water']=float(r[:,5].min());o['min_vapour']=float(r[:,6].min());emit(o)
