"""Actual Q54 shared-correction, finite donor, active phase, gauge controls."""
from core import *
import json,time,hashlib
def record(x):print(json.dumps(x,allow_nan=False),flush=True)
def stable(m,p,T,s,w,u=None,lever=.5):
 T,s,w=np.broadcast_to(T,(m.n,)),np.broadcast_to(s,(m.n,)),np.broadcast_to(w,(m.n,));v=np.empty_like(T)
 for k,mask in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:
  if mask.any():v[mask]=thermo.th.sat_v(T[mask],s[mask],w[mask],p,k)
 L=np.where(T>thermo.TM,w-v,np.where(T==thermo.TM,(w-v)*lever,0.))
 return state(s,T,w,v,L,m,p,u)
def diagnostic(q,m,p):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p);a=m.area/m.area.sum();mean=lambda x:float(a@x)
 return dict(Tmin=float(T.min()),Tmax=float(T.max()),W=mean(w),V=mean(v),I=mean(i),L=mean(l),triple_mixed=int(np.count_nonzero((i>1e-10)&(l>1e-10))),cold=int(np.count_nonzero(T<thermo.TM)),warm=int(np.count_nonzero(T>thermo.TM)),mean_wind=float(a@np.linalg.norm(u,axis=1)))
def audit_run(q,m,p,sec,high=True,active=True,dtmax=np.inf):
 stats=dict(stages=0,scatter=0.,face_relation=0.,min_species=1e30,phase_conserved=0.,min_alpha=1.,max_gross=0.,raw_mixed_noncaloric=0)
 def cb(**r):
  q0,raw,final,F,dt=r['old'],r['raw'],r['final'],r['flux'],r['dt'];f=np.zeros((m.n,8));np.add.at(f,m.l,-F);np.add.at(f,m.r,F);f*=dt/m.area[:,None];f[:,1]+=r['heat']*dt
  def col(x):return np.column_stack((x[:,0],x[:,4],x[:,5],x[:,6],j_density(x,m,p),x[:,0]-x[:,5],x[:,5]-x[:,6]-x[:,7],x[:,7]))
  a,b=col(q0),col(raw);err=np.max(abs(b-a-f)/np.maximum(1,np.maximum(abs(a),abs(b))));stats['scatter']=max(stats['scatter'],float(err))
  assert err<1e-10 and np.array_equal(raw[:,:6],final[:,:6])
  assert np.array_equal(r['low_raw'][:,:6],r['low_final'][:,:6]);quantities(r['low_final'],p)
  face=r['low_flux']+r['alpha'][:,None]*(r['high_flux']-r['low_flux']);err2=np.max(abs(face-F)/np.maximum(1,np.maximum(abs(r['low_flux']),abs(r['high_flux']))))
  stats['face_relation']=max(stats['face_relation'],float(err2));assert err2<1e-10 and np.all((r['alpha']>=0)&(r['alpha']<=1))
  s,u,w,v,d,i,l=thermo.masses(raw);stats['min_species']=min(stats['min_species'],float(min(d.min(),v.min(),i.min(),l.min())))
  dv,_=base.require_donor(q0,F,dt,m);stats['max_gross']=max(stats['max_gross'],dv);stats['min_alpha']=min(stats['min_alpha'],float(r['alpha'].min()))
  try:quantities(raw,p)
  except ValueError:stats['raw_mixed_noncaloric']+=1
  stats['stages']+=1
 t=time.perf_counter();r,l=run(q,m,p,sec,high=high,active=active,dtmax=dtmax,on_flux=cb);cpu=time.perf_counter()-t
 assert max(abs(l[k]) for k in ('total_relative','dry_relative','water_relative','energy_relative_residual','vapour_budget_relative','liquid_budget_relative','axial_characteristic_relative_residual'))<1e-9
 return r,dict(cells=m.n,seconds=sec,dtmax=None if np.isinf(dtmax) else dtmax,high=high,active=active,cpu=cpu,initial=diagnostic(q,m,p),final=diagnostic(r,m,p),ledger=l,audit=stats)
def mixed(m,p):
 x,y,z=m.xyz.T;u=12*np.cross([0,0,1.],m.xyz)
 return stable(m,p,thermo.TM+4*x,4300*(1+.02*y),250+30*z,u)
def dilute(m,p):
 x,y,z=m.xyz.T;u=12*np.cross([0,0,1.],m.xyz);T=np.full(m.n,210.);wc=2e-6*(1+.85*x)
 A=(.5*12**2+p.rotation*m.radius*12)/((p.R*(1-wc)+p.Rv*wc)*T);s=170*np.exp(A*(1-z*z));return state(s,T,s*wc,s*wc,0,m,p,u)
def var(q,m):
 f=q[:,5]/q[:,0];M=m.area*q[:,0];return float(M@((f-M@f/M.sum())**2)/M.sum())
if __name__=='__main__':
 p=Parameters(Tmin=155,Tmax=310)
 for lv,sec in [(1,88775),(2,88775)]:
  m=Mesh(lv);q=dilute(m,p);x,y,z=m.xyz.T;ang=12*sec/m.radius;exact=2e-6*(1+.85*(x*np.cos(ang)+y*np.sin(ang)))
  for high in (False,True):
   r,out=audit_run(q,m,p,sec,high);out.update(test='dilute',variance_ratio=var(r,m)/var(q,m),approx_L1=float(m.area@abs(r[:,5]/r[:,0]-exact)/m.area.sum()));record(out)
 # Actual 80 mixed and 320 full sol same Q49 conditions.
 for lv,sec in [(1,7200),(2,88775)]:
  m=Mesh(lv);q=mixed(m,p)
  for high in (False,True):
   r,out=audit_run(q,m,p,sec,high);out.update(test='mixed',variance_ratio=var(r,m)/var(q,m));record(out)
 # Exact-empty wet/dry front.
 m=Mesh(1);x,y,z=m.xyz.T;u=10*np.cross([0,0,1.],m.xyz);q=stable(m,p,thermo.TM+5*x,4300,250*(x>.1),u)
 for high in (False,True):
  r,out=audit_run(q,m,p,3600,high);out.update(test='zero_wet_dry',variance_ratio=var(r,m)/var(q,m));record(out)
 # Exact Q47 prior high gauge counterexample (frozen phase).
 m=Mesh(2);x,y,z=m.xyz.T;s=2200*(1+.003*x);T=285+.15*y;w=s*(.10+.01*x);v=thermo.th.sat_v(T,s,w,p,'liquid')*.998;v[x>0]=w[x>0];l=w-v;u=12*np.cross([0,0,1.],m.xyz);q=state(s,T,w,v,l,m,p,u)
 for active in (False,True):
  r,lo=run(q,m,p,600,active=active,dtmax=100)
  for href in (2312345.67,7e6,-7e6):
   pg=replace(p,href=href);qg=q.copy();qg[:,4]+=pg.href*w
   rr,hi=run(qg,m,pg,600,active=active,dtmax=100);rr[:,4]-=href*rr[:,5]
   record(dict(test='warm_zero_gauge',href=href,active=active,max_component_relative=float(np.max(abs(rr-r)/np.maximum(1,abs(r)))),maxT=float(np.max(abs(quantities(rr,p)[2]-quantities(r,p)[2]))),max_W=float(np.max(abs(rr[:,5]-r[:,5]))),max_E=float(np.max(abs(rr[:,4]-r[:,4]))),max_wind=float(np.max(np.linalg.norm(quantities(rr,p)[1]-quantities(r,p)[1],axis=1))),steps=[lo['steps'],hi['steps']],alpha=[lo['mean_alpha'],hi['mean_alpha']]))
