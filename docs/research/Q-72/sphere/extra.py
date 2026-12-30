"""Q72 phase-valid anchor equivalence, terrain guard control and mixed gauge."""
from test import *
for lev in (2,3):
 m,z,dry,_,_,_=setup(lev);q=perturb(hydro(m,z,.001),m,.01)
 for high,guard in [(True,False),(True,True)]:
  r,o=runner('actual_terrain_entropy_guard',q,m,p,z,3600.,high=high,entropy_guard=guard);o['entropy_change']=q60.entropy_delta(thermal(q,z,p),thermal(r,z,p),m.area,p);emit(o)
# Actual Q66 low anchor bitwise check, not just numerical ledger.
m,z,dry,_,_,_=setup(2);x,y,zz=m.xyz.T;q=perturb(hydro(m,z,.001),m,.01)
a,ai=q66.run(q,z,m,p,600.,dtmax=100.);b,bi=run(q,z,m,p,600.,high=False,dtmax=100.);emit(dict(test='actual_Q66_low_anchor',kind='all_vapour',bitwise=bool(np.array_equal(a,b)),max_delta=float(np.max(abs(a-b))),steps=[ai['steps'],bi['steps']]))
T=thermo.TM+4*x;w=250+30*zz;s=dry+w;v=np.empty(m.n)
for kind,mask in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:v[mask]=thermo.th.sat_v(T[mask],s[mask],w[mask],p,kind)
l=np.where(T>thermo.TM,w-v,0.);u=12*np.cross([0,0,1.],m.xyz);q=state(s,T,w,v,l,m,p,z,u)
a,ai=q66.run(q,z,m,p,600.,dtmax=100.);b,bi=run(q,z,m,p,600.,high=False,dtmax=100.);emit(dict(test='actual_Q66_low_anchor',kind='mixed',bitwise=bool(np.array_equal(a,b)),max_delta=float(np.max(abs(a-b))),steps=[ai['steps'],bi['steps']]))
# Mixed existing liquid-zero and cross-triple gauge remains a distinct test.
ref,ri=run(q,z,m,p,600.,dtmax=100.)
for dz,href in [(1e5,2.31234567e6),(-1e5,-7e6)]:
 pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];rr,li=run(a,z+dz,m,pg,600.,dtmax=100.);rr[:,4]-=p.g*dz*rr[:,0]+href*rr[:,5]
 emit(dict(test='mixed_datum_href_gauge',dz=dz,href=href,steps=[ri['steps'],li['steps']],alpha=[ri['mean_alpha'],li['mean_alpha']],invalid_faces=[ri['invalid_high_faces'],li['invalid_high_faces']],max_relative=float(np.max(abs(rr-ref)/np.maximum(1,abs(ref)))),max_W=float(np.max(abs(rr[:,5]-ref[:,5]))),max_V=float(np.max(abs(rr[:,6]-ref[:,6]))),max_L=float(np.max(abs(rr[:,7]-ref[:,7]))),max_wind=float(np.max(np.linalg.norm(quantities(rr,p,z)[1]-quantities(ref,p,z)[1],axis=1))),max_T=float(np.max(abs(quantities(rr,p,z)[2]-quantities(ref,p,z)[2]))),max_E=float(np.max(abs(rr[:,4]-ref[:,4])))))
