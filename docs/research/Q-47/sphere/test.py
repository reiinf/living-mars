"""Independent actual accepted Euler flux and nonlinear phase controls."""
from core import *
import json,time,hashlib
def record(x):print(json.dumps(x,allow_nan=False),flush=True)
def delta(old,new,m,p,fun=entropy_area):
 a=np.asarray(m.area,np.longdouble);return float(np.sum(a*(fun(new.astype(np.longdouble),p)-fun(old.astype(np.longdouble),p)))/np.sum(a*old[:,0]))
def quantify(q,m,p,sec,high=True,active=True,kind='auto',dtmax=np.inf):
 kind=branch(q,p,kind)[0];stats=dict(stages=0,scatter=0.,identity=0.,zonal=0.,source=0.,margin=0.,correction=0.,min_stage_delta=1e30,min_phase_delta=1e30,lowfallback=0,boundary_repairs=0,liquid_exact=True)
 def aud(e1,e2,dt):
  for e in e1,e2:
   stats['stages']+=1
   for k,v in [('identity','entropy_identity_relative'),('source','source_relative'),('zonal','zonal_relative'),('correction','max_ec_correction_relative')]:stats[k]=max(stats[k],abs(e[v]))
   stats['margin']=min(stats['margin'],e['min_margin']);stats['lowfallback']+=e['low_fallback_count'];stats['boundary_repairs']+=e['boundary_repair_count']
 def col(x):return np.column_stack((x[:,0],x[:,4],x[:,5],x[:,6],j_density(x,m,p),x[:,0]-x[:,5],x[:,5]-x[:,6]-x[:,7],x[:,7]))
 def ledger(**x):
  for i,q0,q1 in [(1,x['old'],x['stage1_raw']),(2,x['stage1'],x['stage2_raw'])]:
   f=x['flux'+str(i)];v=np.zeros((m.n,8));np.add.at(v,m.l,-f);np.add.at(v,m.r,f);v*=x['dt']/m.area[:,None]
   a,b=col(q0),col(q1);err=np.max(abs(b-a-v)/np.maximum(1,np.maximum(abs(a),abs(b))))
   stats['scatter']=max(stats['scatter'],float(err));stats['min_stage_delta']=min(stats['min_stage_delta'],delta(q0,q1,m,p))
   stats['liquid_exact'] &= bool(np.all(q1[:,5]-q1[:,6]-q1[:,7]==0)) if kind=='liquid' else bool(np.all(q1[:,7]==0))
  for a,b in [(x['stage1_raw'],x['stage1']),(x['final_raw'],x['final'])]:
   stats['min_phase_delta']=min(stats['min_phase_delta'],delta(a,b,m,p,entropy_pressure))
 t=time.perf_counter();r,l=run(q,m,p,sec,kind=kind,high=high,active=active,dtmax=dtmax,on_entropy=aud,on_flux=ledger);cpu=time.perf_counter()-t
 assert max(stats['identity'],stats['source'],stats['zonal'],abs(stats['margin']),stats['scatter'])<1e-10
 assert stats['liquid_exact']
 return r,dict(cells=m.n,seconds=sec,kind=kind,active=active,high=high,dtmax=None if np.isinf(dtmax) else dtmax,cpu=cpu,stats=stats,ledger=l,entropy_area_delta=delta(q,r,m,p),entropy_pressure_delta=delta(q,r,m,p,entropy_pressure))
def make_case(m,p,kind,sharp=False):
 x,y,z=m.xyz.T;u=12*np.cross([0,0,1.],m.xyz)
 if kind=='ice':
  T=188+1.5*y;s0=170.;wc=(.005+.004*x)/170
  if sharp:wc=np.where(x>.1,5e-5,1e-8)
 else:
  T=285+1.5*y;s0=16000/p.g;wc=.070+.012*x
  if sharp:wc=np.where(x>.1,.085,.035)
 # use stable, finite q45 pressure saturation at initial state
 s=s0*np.exp((.5*12**2+p.rotation*m.radius*12)/(p.R*T)*(1-z*z));w=s*wc
 from thermo_adapter import thermo
 v=thermo.sat_v(T,s,w,p,kind);l=w-v if kind=='liquid' else 0
 return state(s,T,w,v,l,m,p,u)
def var(q,m):
 f=q[:,5]/q[:,0];M=m.area*q[:,0];return float(M@((f-M@f/M.sum())**2)/M.sum())
if __name__=='__main__':
 p=Parameters(Tmin=155,Tmax=310)
 for lv,kind,sec,sharp in [(1,'ice',7200,False),(1,'liquid',3600,False),(1,'ice',3600,True),(1,'liquid',1800,True),(2,'liquid',1800,False)]:
  m=Mesh(lv);q=make_case(m,p,kind,sharp)
  for high in (False,True):
   r,l=quantify(q,m,p,sec,high,True,kind);l.update(test='active_front',sharp=sharp,variance_ratio=var(r,m)/var(q,m),initial_mean_L=float(m.area@q[:,7]/m.area.sum()),final_mean_L=float(m.area@r[:,7]/m.area.sum()),initial_mean_I=float(m.area@(q[:,5]-q[:,6]-q[:,7])/m.area.sum()),final_mean_I=float(m.area@(r[:,5]-r[:,6]-r[:,7])/m.area.sum()))
   record(l)
 # Stable warm liquid and cold nonlinear actual energy gauge, fixed horizon
 for kind in ('ice','liquid'):
  m=Mesh(1);q=make_case(m,p,kind);pg=replace(p,href=+7e6);qq=q.copy();qq[:,4]+=pg.href*qq[:,5]
  r,lo=run(q,m,p,360,kind=kind,dtmax=60);rr,hi=run(qq,m,pg,360,kind=kind,dtmax=60);rr[:,4]-=pg.href*rr[:,5]
  record(dict(test='gauge',kind=kind,component_relative=float(np.max(abs(rr-r)/np.maximum(1,abs(r)))),T_abs=float(np.max(abs(quantities(r,p,kind=kind)[2]-quantities(rr,p,kind=kind)[2])))))
 # Explicit domain: one-family mixture does not permit crossing or triple.
 m=Mesh(1)
 for test,fn in [('mixed_zero_vapour',lambda:Reconstruction(m).calc(state(170,200,.001*(m.xyz[:,0]>0),.001*(m.xyz[:,0]>0),0,m,p),p)),
                 ('cross_triple_gas',lambda:state(4300,273.16+4*m.xyz[:,0],1,1,0,m,p)),
                 ('mixed_condensate',lambda:state(4300,273.16,200,100,50,m,p))]:
  try:fn()
  except (RuntimeError,ValueError) as e:record(dict(test=test,rejection=str(e)))
  else:raise AssertionError(test)
