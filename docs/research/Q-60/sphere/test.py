"""Actual Q60 vs Q54 finite-step shared flux and phase controls."""
from core import *
import json,time,hashlib
old=load('q60_q54_prior',root/'Q-54'/'sphere'/'core.py')
prior=load('q60_q54_test',root/'Q-54'/'sphere'/'test.py')

def emit(x):print(json.dumps(x,allow_nan=False),flush=True)
p=Parameters(Tmin=155.,Tmax=310.)
def run_test(name,q,m,p,sec,**kw):
 stats=dict(scatter=0.,face_relation=0.,min_gain=1e99,negative=0,stages=0,anchor_gain=1e99,locality=0)
 def cb(**r):
  q0,raw,final,F,dt=r['old'],r['raw'],r['final'],r['flux'],r['dt'];f=np.zeros((m.n,8));np.add.at(f,m.l,-F);np.add.at(f,m.r,F);f*=dt/m.area[:,None];f[:,1]+=r['heat']*dt
  def col(x):return np.column_stack((x[:,0],x[:,4],x[:,5],x[:,6],j_density(x,m,p),x[:,0]-x[:,5],x[:,5]-x[:,6]-x[:,7],x[:,7]))
  a,b=col(q0),col(raw);e=float(np.max(abs(b-a-f)/np.maximum(1,np.maximum(abs(a),abs(b)))));stats['scatter']=max(stats['scatter'],e)
  assert e<1e-10 and np.array_equal(raw[:,:6],final[:,:6]);assert np.array_equal(r['low_raw'][:,:6],r['low_final'][:,:6]);quantities(r['low_final'],p)
  face=r['low_flux']+r['alpha'][:,None]*(r['high_flux']-r['low_flux']);e=float(np.max(abs(face-F)/np.maximum(1,np.maximum(abs(r['low_flux']),abs(r['high_flux'])))));stats['face_relation']=max(stats['face_relation'],e);assert e<1e-10
  if not kw.get('active',True) or r['correction_stats']['entropy_gain'] is not None:
   gain=entropy_delta(q0,raw,m.area,p);stats['min_gain']=min(stats['min_gain'],gain);stats['negative']+=int(gain < -2e-12);stats['anchor_gain']=min(stats['anchor_gain'],entropy_delta(q0,r['low_raw'],m.area,p))
  if r['correction_stats']['entropy_shrink_rounds'] and not r['correction_stats']['entropy_fallback']:
   stats['locality']+=int(np.any(r['alpha']==1)&np.any(r['alpha']<1))
  stats['stages']+=1
 t=time.perf_counter();z,info=run(q,m,p,sec,on_flux=cb,**kw);cpu=time.perf_counter()-t
 result=dict(test=name,cells=m.n,seconds=sec,params={k:v for k,v in kw.items() if not isinstance(v,float) or np.isfinite(v)},cpu=cpu,stats=stats,ledger=info,variance_ratio=prior.var(z,m)/prior.var(q,m) if prior.var(q,m)>0 else None)
 if not kw.get('active',True) or name=='active_counter':result['entropy_change']=entropy_delta(q,z,m.area,p)
 assert max(abs(info[k]) for k in ('total_relative','dry_relative','water_relative','energy_relative_residual','vapour_budget_relative','liquid_budget_relative','axial_characteristic_relative_residual'))<1e-9
 return z,result
if __name__=='__main__':
 import sys
 mode=sys.argv[1] if len(sys.argv)>1 else 'all'
 if mode in ('counter','active_counter','all'):
  m=Mesh(3);fw=.0002;U=20.;T=210.;re=p.R*(1-fw)+p.Rv*fw;A=(.5*U*U+p.rotation*m.radius*U)/(re*T)
  x,y,z=m.xyz.T;s=170*np.exp(A*(1-z*z))*(1+.01*x);u=U*np.cross([0,0,1.],m.xyz);q=state(s,T,s*fw,s*fw,0,m,p,u)
  for high,guard in [(False,True),(True,False),(True,True)]:
   for cap in (np.inf,30.):
    zz,out=run_test('active_counter' if mode=='active_counter' else 'counter',q,m,p,3600.,high=high,active=mode=='active_counter',dtmax=cap,entropy_guard=guard);emit(out)
 if mode in ('fidelity','all'):
  m=Mesh(2);q=prior.dilute(m,p);x,y,z=m.xyz.T;sec=88775;ang=12*sec/m.radius;exact=2e-6*(1+.85*(x*np.cos(ang)+y*np.sin(ang)))
  for high,guard in [(False,True),(True,False),(True,True)]:
   zz,out=run_test('dilute',q,m,p,sec,high=high,active=False,entropy_guard=guard);out['L1']=float(m.area@abs(zz[:,5]/zz[:,0]-exact)/m.area.sum());emit(out)
 if mode in ('mixed','all'):
  m=Mesh(1);q=prior.mixed(m,p)
  for high in (False,True):
   zz,out=run_test('mixed',q,m,p,7200,high=high,active=True,audit_phase=True);emit(out)
 if mode in ('gauge','all'):
  m=Mesh(2);x,y,z=m.xyz.T;s=2200*(1+.003*x);T=285+.15*y;w=s*(.10+.01*x);v=thermo.th.sat_v(T,s,w,p,'liquid')*.998;v[x>0]=w[x>0];l=w-v;u=12*np.cross([0,0,1.],m.xyz);q=state(s,T,w,v,l,m,p,u)
  r,lo=run(q,m,p,600,active=False,dtmax=100)
  for href in (2312345.67,7e6,-7e6):
   pg=replace(p,href=href);qg=q.copy();qg[:,4]+=pg.href*w;rr,hi=run(qg,m,pg,600,active=False,dtmax=100);rr[:,4]-=href*rr[:,5]
   emit(dict(test='warm_zero_gauge',href=href,max_component_relative=float(np.max(abs(rr-r)/np.maximum(1,abs(r)))),maxT=float(np.max(abs(quantities(rr,p)[2]-quantities(r,p)[2]))),max_W=float(np.max(abs(rr[:,5]-r[:,5]))),max_E=float(np.max(abs(rr[:,4]-r[:,4]))),max_wind=float(np.max(np.linalg.norm(quantities(rr,p)[1]-quantities(r,p)[1],axis=1))),steps=[lo['steps'],hi['steps']],alpha=[lo['mean_alpha'],hi['mean_alpha']]))
