"""Reproducible actual low-order mixed-phase sphere, accepted-stage independent audit."""
from core import *
import json,time,hashlib
from dataclasses import replace
def record(x):print(json.dumps(x,allow_nan=False),flush=True)
def stable(m,p,T,s,w,u=None,lever=.5):
 T,s,w=np.broadcast_to(T,(m.n,)),np.broadcast_to(s,(m.n,)),np.broadcast_to(w,(m.n,));v=np.empty_like(T)
 for kind,mask in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:
  if mask.any():v[mask]=thermo.th.sat_v(T[mask],s[mask],w[mask],p,kind)
 L=np.where(T>thermo.TM,w-v,np.where(T==thermo.TM,(w-v)*lever,0.))
 return state(s,T,w,v,L,m,p,u)
def diagnostic(q,m,p):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p);a=m.area/m.area.sum();mean=lambda x:float(a@x)
 return dict(Tmin=float(T.min()),Tmax=float(T.max()),W=mean(w),V=mean(v),I=mean(i),L=mean(l),triple_mixed=int(np.count_nonzero((i>1e-10)&(l>1e-10))),cold=int(np.count_nonzero(T<thermo.TM)),warm=int(np.count_nonzero(T>thermo.TM)),mean_wind=float(a@np.linalg.norm(u,axis=1)))
def audit_run(q,m,p,sec,dtmax=np.inf,heat=None,quad=4):
 stat=dict(stages=0,max_scatter=0.,max_phase_conserved=0.,min_species=1e30,raw_mixed_noncaloric=0,raw_mixed=0,phase_l1=np.zeros(2),actual_crosses=0)
 def cb(**r):
  q0,raw,final,F,dt=r['old'],r['raw'],r['final'],r['flux'],r['dt'];f=np.zeros((m.n,8));np.add.at(f,m.l,-F);np.add.at(f,m.r,F);f*=dt/m.area[:,None];f[:,1]+=r['heat']*dt
  def col(x):return np.column_stack((x[:,0],x[:,4],x[:,5],x[:,6],j_density(x,m,p),x[:,0]-x[:,5],x[:,5]-x[:,6]-x[:,7],x[:,7]))
  a,b=col(q0),col(raw);err=np.max(abs(b-a-f)/np.maximum(1,np.maximum(abs(a),abs(b))))
  stat['max_scatter']=max(stat['max_scatter'],float(err));stat['stages']+=1
  assert err<1e-10
  assert np.array_equal(raw[:,:6],final[:,:6])
  stat['max_phase_conserved']=max(stat['max_phase_conserved'],float(np.max(abs(raw[:,:6]-final[:,:6]))))
  s,u,w,v,d,i,l=thermo.masses(raw);stat['min_species']=min(stat['min_species'],float(min(d.min(),v.min(),i.min(),l.min())))
  stat['raw_mixed']+=int(np.count_nonzero((i>1e-10)&(l>1e-10)))
  # No raw entropy evaluation. Count cases in which raw caloric state would
  # be invalid, then confirm actual projection returns finite stable state.
  try:quantities(raw,p)
  except ValueError:stat['raw_mixed_noncaloric']+=1
  t0=quantities(q0,p)[2];t1=quantities(final,p)[2]
  stat['actual_crosses']+=int(np.count_nonzero((t0<thermo.TM)&(t1>thermo.TM)|(t0>thermo.TM)&(t1<thermo.TM)))
  stat['phase_l1']+=m.area@abs(r['phase_delta'])/m.area.sum()
 t=time.perf_counter();r,l=run(q,m,p,sec,dtmax=dtmax,heat=heat,on_flux=cb,quad=quad);cpu=time.perf_counter()-t
 stat['phase_l1']=stat['phase_l1'].tolist()
 assert max(abs(l[k]) for k in ('total_relative','dry_relative','water_relative','energy_relative_residual','vapour_budget_relative','liquid_budget_relative','axial_characteristic_relative_residual'))<1e-9
 return r,dict(cells=m.n,seconds=sec,dtmax=None if np.isinf(dtmax) else dtmax,cpu=cpu,initial=diagnostic(q,m,p),final=diagnostic(r,m,p),ledger=l,audit=stat)
def mixed(m,p):
 x,y,z=m.xyz.T;u=12*np.cross([0,0,1.],m.xyz)
 return stable(m,p,thermo.TM+4*x,4300*(1+.02*y),250+30*z,u)
if __name__=='__main__':
 p=Parameters(Tmin=155,Tmax=310)
 # Dry exact rotational family from actual prior geometry.
 for lv in (1,2):
  m=Mesh(lv);d=geo.equilibrium(m,geo.Parameters(),12,210);s,u,T,_=geo.vars(d,geo.Parameters());q=state(s,T,0,0,0,m,p,u)
  r,out=audit_run(q,m,p,88775);out.update(test='dry_rotation',state_relative=float(np.max(abs(r-q)/np.maximum(1,abs(q)))));record(out)
 # Actual mixed fields and sharp dry/wet exact zero controls.
 for lv,sec in [(1,7200),(2,88775)]:
  m=Mesh(lv);q=mixed(m,p);r,out=audit_run(q,m,p,sec);out['test']='mixed';record(out)
 m=Mesh(1);x,y,z=m.xyz.T;u=10*np.cross([0,0,1.],m.xyz)
 q=stable(m,p,thermo.TM+5*x,4300,250*(x>.1),u)
 r,out=audit_run(q,m,p,3600);out['test']='zero_wet_dry';record(out)
 # Finite direct heating near triple, actual stable lever and transition.
 # No claim of natural Mars heat; explicitly specified diagnostic forcing.
 m=Mesh(1);T0=272.9;s=4300.;v0=float(thermo.th.sat_v(T0,s,250.,p,'ice'));w=v0+4.
 q=stable(m,p,T0,s,w)
 for cap in (120.,60.,30.):
  r,out=audit_run(q,m,p,15000.,cap,heat=lambda t:np.full(m.n,300.));out['test']='finite_heat_cross';record(out)
 # Previous mixed zero liquid gauge challenge no high-order limiter.
 m=Mesh(2);x,y,z=m.xyz.T;s=2200*(1+.003*x);T=285+.15*y;w=s*(.10+.01*x);v=thermo.th.sat_v(T,s,w,p,'liquid')*.998;v[x>0]=w[x>0];l=w-v;u=12*np.cross([0,0,1.],m.xyz)
 q=state(s,T,w,v,l,m,p,u);pg=replace(p,href=2312345.67);qg=q.copy();qg[:,4]+=pg.href*w
 r,a=run(q,m,p,600,dtmax=100);rg,b=run(qg,m,pg,600,dtmax=100);rg[:,4]-=pg.href*rg[:,5]
 record(dict(test='warm_zero_gauge',max_component_relative=float(np.max(abs(r-rg)/np.maximum(1.,abs(r)))),maxT=float(np.max(abs(quantities(r,p)[2]-quantities(rg,p)[2]))),max_wind=float(np.max(np.linalg.norm(quantities(r,p)[1]-quantities(rg,p)[1],axis=1))),max_W=float(np.max(abs(r[:,5]-rg[:,5]))),max_E=float(np.max(abs(r[:,4]-rg[:,4]))),steps=[a['steps'],b['steps']]))
 # Domain fail-closed from total E beyond 310K.
 q=stable(Mesh(1),p,309.5,4300,0.)
 try:run(q,Mesh(1),p,600.,dtmax=120,heat=lambda t:np.full(80,1e8))
 except RuntimeError as e:record(dict(test='unsupported_heat',rejection=str(e)))
 else:raise AssertionError('unsupported heat accepted')
