"""Locate first exact-zero gas donor-limiter gauge divergence, actual Q79 callbacks."""
from test import *
prior=load('q79_archived_uniform_budget',Path(__file__).with_name('core-pre-budget.py'))
m,z,dry,_,_,_=setup(2);x,y,zz=m.xyz.T;W=.001*dry*(x>0);q=state(dry,T0,W,W,0,m,p,z);dz=1e5;href=2312345.67;pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];rr=[];ss=[]
_,_=prior.run(q,z,m,p,1800.,on_flux=lambda **r:rr.append(r));_,_=prior.run(a,z+dz,m,pg,1800.,on_flux=lambda **r:ss.append(r))
def ratio(rec):
 q=rec['old'];low=rec['low_flux'];high=rec['high_flux'];dt=rec['dt'];s,u,w,v,d,i,l=thermo.masses(q);stocks=np.column_stack((s,d,v,i,l));f0=low[:,[0,5,3,6,7]];fh=high[:,[0,5,3,6,7]]
 out0=m.accumulate(np.maximum(f0,0),np.maximum(-f0,0));el=np.maximum(0,np.maximum(fh,0)-np.maximum(f0,0));er=np.maximum(0,np.maximum(-fh,0)-np.maximum(-f0,0));extra=m.accumulate(el,er);allow=(1-64*np.finfo(float).eps)*m.area[:,None]*stocks/dt-out0;rat=np.ones_like(extra);np.divide(np.maximum(0,allow),extra,out=rat,where=extra>0);rat=np.minimum(1,rat)
 return stocks,out0,extra,allow,rat,el,er
for k,(r,t) in enumerate(zip(rr,ss)):
 d=abs(r['alpha']-t['alpha']);j=int(np.argmax(d));qa=r['old'];qb=t['old'].copy();qb[:,4]-=p.g*dz*qb[:,0]+href*qb[:,5];new=abs(qa-qb);print(json.dumps(dict(stage=k,alpha_max=float(d.max()),alpha_edge=j,alpha=[float(r['alpha'][j]),float(t['alpha'][j])],old_water_max=float(new[:,5].max()),old_E_max=float(new[:,4].max()),lowF_delta=float(np.max(abs(r['low_flux'][j,[0,5,3,6,7]]-t['low_flux'][j,[0,5,3,6,7]]))),highF_delta=float(np.max(abs(r['high_flux'][j,[0,5,3,6,7]]-t['high_flux'][j,[0,5,3,6,7]]))))))
 if d.max()>1e-5:
  for name,rec in [('base',r),('gauge',t)]:
   stocks,out,extra,allow,rat,el,er=ratio(rec);l=m.l[j];ri=m.r[j];print(json.dumps(dict(stage=k,name=name,edge=j,cells=[int(l),int(ri)],low=rec['low_flux'][j,[0,5,3,6,7]].tolist(),high=rec['high_flux'][j,[0,5,3,6,7]].tolist(),stocks=stocks[[l,ri]].tolist(),out=out[[l,ri]].tolist(),extra=extra[[l,ri]].tolist(),allow=allow[[l,ri]].tolist(),rat=rat[[l,ri]].tolist(),out_extra_L=el[j].tolist(),out_extra_R=er[j].tolist())))
  break
