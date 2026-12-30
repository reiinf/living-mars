"""Moist mean terrain rest, wrong-R negative, actual Q60 flat and dry limit."""
from test import *
m,z,dry,zmean,alt,_=setup(2);fw=.001
# Real arithmetic mean DEM with its own single stock normalization.
q=hydro(m,zmean,fw);r,o=runner('moist_mean_rest',q,m,p,zmean,3600.);emit(o)
# Wrong-R initial distribution: same stock/terrain/T but dry R in pressure law.
s=dry/(1-fw);w=fw*s;q=state(s,T0,w,w,0,m,p,z);r,o=runner('moist_wrong_dry_R',q,m,p,z,3600.);emit(o)
# Use actual Q60 low flat entry point on exactly same moist hydrostatic stock.
q=hydro(m,z,fw);flat=state(q[:,0],T0,q[:,5],q[:,6],0,m,p,0.);r,i=q60.run(flat,m,p,3600.,high=False,active=True);ours,oi=run(flat,0.,m,p,3600.)
emit(dict(test='actual_Q60_flat_same_stock',cells=m.n,Q60=diag(r,m,p,0.),Q66=diag(ours,m,p,0.),max_difference=float(np.max(abs(r-ours)/np.maximum(1,abs(r)))),Q60_ledger=i,Q66_ledger=oi))
# Direct dry Q66 vs actual Q60 low on flat, no phase/water changes.
x,y,zz=m.xyz.T;q=state(170*(1+.01*x),210.,0.,0.,0.,m,p,0.);r,i=q60.run(q,m,p,3600.,high=False,active=False);o,oi=run(q,0.,m,p,3600.,active=False)
emit(dict(test='actual_Q60_flat_dry_limit',cells=m.n,max_difference=float(np.max(abs(r-o)/np.maximum(1,abs(r)))),maxwind_difference=float(np.max(np.linalg.norm(quantities(r,p,0.)[1]-quantities(o,p,0.)[1],axis=1))),steps=[i['steps'],oi['steps']],Q60_ledger=i,Q66_ledger=oi))
# Mixed phase datum/reference gauge on actual terrain (no S_A claim).
T=thermo.TM+4*x;w=250+30*zz;s=dry+w;v=np.empty(m.n)
for kind,mask in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:v[mask]=thermo.th.sat_v(T[mask],s[mask],w[mask],p,kind)
l=np.where(T>thermo.TM,w-v,0.);u=12*np.cross([0,0,1.],m.xyz);q=state(s,T,w,v,l,m,p,z,u);ref,ri=run(q,z,m,p,600.,dtmax=100.)
for dz,href in [(1e5,2.31234567e6),(-1e5,-7e6)]:
 pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];rr,li=run(a,z+dz,m,pg,600.,dtmax=100.);rr[:,4]-=p.g*dz*rr[:,0]+href*rr[:,5]
 emit(dict(test='mixed_datum_href_gauge',dz=dz,href=href,steps=[ri['steps'],li['steps']],retries=[ri['retries'],li['retries']],max_relative=float(np.max(abs(rr-ref)/np.maximum(1,abs(ref)))),max_W=float(np.max(abs(rr[:,5]-ref[:,5]))),max_V=float(np.max(abs(rr[:,6]-ref[:,6]))),max_L=float(np.max(abs(rr[:,7]-ref[:,7]))),max_wind=float(np.max(np.linalg.norm(quantities(rr,p,z)[1]-quantities(ref,p,z)[1],axis=1))),max_T=float(np.max(abs(quantities(rr,p,z)[2]-quantities(ref,p,z)[2]))),max_E=float(np.max(abs(rr[:,4]-ref[:,4])))))
# Original unmatched mean diagnostic disabled entropy guard; replay actual guarded too.
for lev in (2,3):
 m,z,dry,zmean,alt,_=setup(lev);q=state(dry,T0,0.,0.,0.,m,p,zmean);r,o=runner('dry_unmatched_mean_guarded',q,m,p,zmean,3600.);emit(o)
