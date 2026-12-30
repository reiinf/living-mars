"""Actual Q59 terrain + Q79 conserved q8 tests, independent callback scatter."""
from core import *
import json,time,hashlib
J=json.loads((root/'Q-59'/'results.json').read_text());p=Parameters(R=J['dryR'],Tmin=155,Tmax=310);M=J['finiteDryMassKg'];T0=J['sourceGrid'][1]['TK'];pref=J['sourceGrid'][1]['referenceSeaLevelPa'];H=J['sourceGrid'][1]['Hm']
def emit(v):print(json.dumps(v,allow_nan=False),flush=True)
def setup(lev):
 m=Mesh(lev,J['radiusM']);path=root/'Q-59'/f'terrain-{m.n}.npz';a=np.load(path);assert np.array_equal(a['xyz'],m.xyz) and np.array_equal(a['meshArea'],m.area)
 dry=a['dryMassKgM2'][1];z=-H*np.log(p.g*dry/pref);return m,z,dry,a['elevationMean'],a['dryMassMeanElevationApproxKgM2'][1],hashlib.sha256(path.read_bytes()).hexdigest()
def hydro(m,z,fw,temperature=T0):
 # A single finite dry stock initialization; no subsequent rescaling.
 re=p.R*(1-fw)+p.Rv*fw;v=np.exp(-p.g*(z-z.min())/(re*temperature));s=v*(M/((1-fw)*(m.area@v)));w=fw*s
 return state(s,temperature,w,w,0,m,p,z)
def perturb(q,m,eps):
 x,y,z=m.xyz.T;f=x+.4*y*z;d=q[:,0]*(1+eps*f);coef=(m.area@q[:,0])/(m.area@d);return q*(coef*(1+eps*f))[:,None]
def diag(q,m,p,z):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p,z);a=m.area/m.area.sum();r=lambda x:float(a@x)
 return dict(rms_wind=float((a@np.sum(u*u,axis=1))**.5),max_wind=float(np.max(np.linalg.norm(u,axis=1))),Tmin=float(T.min()),Tmax=float(T.max()),W=r(w),V=r(v),I=r(i),L=r(l),dry_kg=float(m.area@d),water_kg=float(m.area@w),triple_mixed=int(np.count_nonzero((i>1e-10)&(l>1e-10))))
def runner(name,q,m,p,z,sec,**kw):
 stats=dict(stages=0,scatter=0.,torque_stage=0.,torque_rate_max_abs=0.,raw_phase_conserved=True,min_alpha_gain=1e99,face_relation=0.,min_alpha=1.,local_entropy_repaired=0,local_stages=0,zero_edge_nonlow=0,stencil_violations=0,trace_violations=0,min_positive_gate=1.,max_gate=0.)
 def col(x):return np.column_stack((x[:,0],x[:,4],x[:,5],x[:,6],j_density(x,m,p),x[:,0]-x[:,5],(x[:,5]-x[:,6])-x[:,7],x[:,7]))
 def cb(**r):
  q0,raw,final,F,dt=r['old'],r['raw'],r['final'],r['flux'],r['dt'];f=np.zeros((m.n,8));np.add.at(f,m.l,-F);np.add.at(f,m.r,F);f*=dt/m.area[:,None];f[:,1]+=r['heat']*dt;f[:,4]+=dt*r['j_source']
  a,b=col(q0),col(raw);e=float(np.max(abs(b-a-f)/np.maximum(1,np.maximum(abs(a),abs(b)))));stats['scatter']=max(stats['scatter'],e);assert e<1e-10
  a0=r['low_raw'];b0=r['low_final'];assert np.array_equal(a0[:,:6],b0[:,:6]);quantities(b0,p,z)
  face=r['low_flux']+r['alpha'][:,None]*(r['high_flux']-r['low_flux']);e=float(np.max(abs(face-F)/np.maximum(1,np.maximum(abs(r['low_flux']),abs(r['high_flux'])))));stats['face_relation']=max(stats['face_relation'],e);assert e<1e-10
  ew=r['edge_weight'];sw=r['stencil_weight'];tl=r['trace_weight_left'];tr=r['trace_weight_right'];assert np.all((ew>=0)&(ew<=1));stats['stencil_violations']+=int(np.count_nonzero(ew>sw));stats['trace_violations']+=int(np.count_nonzero((ew>tl)|(ew>tr)));stats['zero_edge_nonlow']+=int(np.count_nonzero(np.any(F[ew==0]!=r['low_flux'][ew==0],axis=1)));assert not(stats['stencil_violations'] or stats['trace_violations'] or stats['zero_edge_nonlow']);stats['local_stages']+=int(np.any(ew>0)&np.any(ew==0));stats['max_gate']=max(stats['max_gate'],float(ew.max()));
  if np.any(ew>0):stats['min_positive_gate']=min(stats['min_positive_gate'],float(ew[ew>0].min()))
  stats['min_alpha']=min(stats['min_alpha'],float(r['alpha'].min()));stats['local_entropy_repaired']+=int(r['correction_stats']['entropy_shrink_rounds']>0 and np.any(r['alpha']==1)&np.any(r['alpha']<1))
  stats['raw_phase_conserved'] &= bool(np.array_equal(raw[:,:6],final[:,:6]));assert stats['raw_phase_conserved']
  js=np.zeros(m.n);np.add.at(js,m.l,r['j_face_left']);np.add.at(js,m.r,-r['j_face_right']);st=float(np.max(abs(js/m.area-r['j_source'])/np.maximum(1,abs(r['j_source']))));stats['torque_stage']=max(stats['torque_stage'],st);stats['torque_rate_max_abs']=max(stats['torque_rate_max_abs'],float(abs(np.sum(js,dtype=np.longdouble))))
  if r['entropy_gain'] is not None:stats['min_alpha_gain']=min(stats['min_alpha_gain'],r['entropy_gain'])
  stats['stages']+=1
 t=time.perf_counter();r,l=run(q,z,m,p,sec,on_flux=cb,**kw);cpu=time.perf_counter()-t
 assert max(abs(l[k]) for k in ('total_relative','dry_relative','water_relative','energy_relative_residual','vapour_budget_relative','liquid_budget_relative','axial_characteristic_relative_residual'))<1e-9
 a,b=diag(q,m,p,z),diag(r,m,p,z);out=dict(test=name,cells=m.n,seconds=sec,params={k:v for k,v in kw.items() if not isinstance(v,float) or np.isfinite(v)},cpu=cpu,initial=a,final=b,ledger=l,audit=stats,max_dT=float(np.max(abs(quantities(r,p,z)[2]-quantities(q,p,z)[2]))),mass_L1=float(m.area@abs(r[:,0]-q[:,0])/(m.area@q[:,0])))
 return r,out

def accel(q,m,p,z,eps,fw,high):
 x,y,zz=m.xyz.T;f=x+.4*y*zz;g=np.column_stack((np.ones(m.n),.4*zz,.4*y));g-=np.sum(g*m.xyz,axis=1)[:,None]*m.xyz
 exact=-(p.R*(1-fw)+p.Rv*fw)*T0*eps*g/(m.radius*(1+eps*f[:,None]));got=[]
 def cb(**r):got.append((r['raw'][:,1:4]-r['old'][:,1:4])/(r['dt']*r['old'][:,0,None]))
 _,info=run(q,z,m,p,1.,high=high,on_flux=cb);got=got[0];a=m.area/m.area.sum();err=float((a@np.sum((got-exact)**2,axis=1)/(a@np.sum(exact*exact,axis=1)))**.5);cos=float((a@np.sum(got*exact,axis=1))/(a@np.sum(got*got,axis=1)*(a@np.sum(exact*exact,axis=1)))**.5)
 return dict(test='initial_acceleration',cells=m.n,eps=eps,fw=fw,high=high,relative_rms=err,cosine=cos,rms_actual=float((a@np.sum(got*got,axis=1))**.5),rms_exact=float((a@np.sum(exact*exact,axis=1))**.5),ledger=info)
def variance(q,m):
 f=q[:,5]/q[:,0];M=m.area*q[:,0];return float(M@((f-M@f/M.sum())**2)/M.sum())
q72=load('q79_prior_q72',root/'Q-72'/'sphere'/'core.py')
def mixed_state(m,z,dry,kind='prior'):
 x,y,zz=m.xyz.T;T=thermo.TM+4*y;u=15*np.cross([0.,0.,1.],m.xyz)+4*(np.array([0.,0.,1.])-zz[:,None]*m.xyz)
 if kind=='prior':w=np.where(x<-.4,0.,250+30*zz)
 elif kind=='island':w=np.where(x>.82,250+30*zz,.001*dry*(1+.8*y));T=np.where(x>.82,T,T0)
 elif kind=='single':w=.001*dry*(1+.8*y);w[13]=250.;T=np.full(m.n,T0);T[13]=thermo.TM-2
 else:raise ValueError(kind)
 ss=dry+w;v=np.empty(m.n)
 for phasekind,idx in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:v[idx]=thermo.th.sat_v(T[idx],ss[idx],w[idx],p,phasekind)
 l=np.where(T>thermo.TM,w-v,0.);return state(ss,T,w,v,l,m,p,z,u)
def compare_prior(name,q,m,p,z,sec):
 a,ai=q72.run(q,z,m,p,sec);r,o=runner(name,q,m,p,z,sec,high=True);o['Q72_ledger']=ai;o['Q72_final']=diag(a,m,p,z);o['Q72_variance_ratio']=variance(a,m)/variance(q,m);o['variance_ratio']=variance(r,m)/variance(q,m);o['max_W_difference']=float(np.max(abs(a[:,5]-r[:,5])));return r,o

def gauge_rows(name,q,m,p,z,sec,settings):
 ref,ri=run(q,z,m,p,sec,high=True)
 for dz,href in settings:
  pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];rr,li=run(a,z+dz,m,pg,sec,high=True);rr[:,4]-=p.g*dz*rr[:,0]+href*rr[:,5]
  emit(dict(test=name,dz=dz,href=href,steps=[ri['steps'],li['steps']],alpha=[ri['mean_alpha'],li['mean_alpha']],positive_edges=[ri['high_positive_edges'],li['high_positive_edges']],full_edges=[ri['high_full_edges'],li['high_full_edges']],invalid_faces=[ri['invalid_high_faces'],li['invalid_high_faces']],max_relative=float(np.max(abs(rr-ref)/np.maximum(1,abs(ref)))),max_water=float(np.max(abs(rr[:,5]-ref[:,5]))),max_vapour=float(np.max(abs(rr[:,6]-ref[:,6]))),max_liquid=float(np.max(abs(rr[:,7]-ref[:,7]))),max_wind=float(np.max(np.linalg.norm(quantities(rr,p,z)[1]-quantities(ref,p,z)[1],axis=1))),max_T=float(np.max(abs(quantities(rr,p,z)[2]-quantities(ref,p,z)[2])))))
if __name__=='__main__':
 import sys
 mode=sys.argv[1] if len(sys.argv)>1 else 'all'
 if mode in ('gauge','all'):
  m,z,dry,_,_,_=setup(2);q=mixed_state(m,z,dry,'prior');gauge_rows('prior_mixed_gauge',q,m,p,z,600.,[(1e5,1e8),(-1e5,-1e8),(1e5,7e6),(-1e5,-7e6)])
  x,y,zz=m.xyz.T;W=.001*dry*(x>0);q=state(dry,T0,W,W,0,m,p,z);gauge_rows('strict_gas_zero_gauge',q,m,p,z,1800.,[(1e5,2.31234567e6),(-1e5,-7e6)])
 if mode in ('mixed','all'):
  for lev in (2,3):
   m,z,dry,_,_,_=setup(lev)
   for kind in ('prior','island','single'):
    q=mixed_state(m,z,dry,kind);r,o=compare_prior('MOLA_mixed_'+kind,q,m,p,z,600.);emit(o)
 if mode in ('rest','all'):
  for lev in (2,3):
   m,z,dry,_,_,_=setup(lev)
   for name,q in [('dry_rest',state(dry,T0,0.,0.,0.,m,p,z)),('moist_rest',hydro(m,z,.001)),('moist_perturbation',perturb(hydro(m,z,.001),m,.01))]:
    a,ai=q72.run(q,z,m,p,3600.);r,o=runner(name,q,m,p,z,3600.,high=True);o['bitwise_Q72']=bool(np.array_equal(a,r));o['max_Q72_relative']=float(np.max(abs(a-r)/np.maximum(1,abs(a))));o['Q72_ledger']=ai;emit(o)
 if mode in ('front','all'):
  for lev in (2,3):
   m,z,dry,_,_,_=setup(lev);x,y,zz=m.xyz.T;W=.001*dry*(x>0);q=state(dry,T0,W,W,0,m,p,z)
   for high in (False,True):
    r,o=runner('strict_gas_exact_zero_front',q,m,p,z,1800.,high=high);o['variance_ratio']=variance(r,m)/variance(q,m);o['initial_exact_empty']=int(np.count_nonzero(W==0));o['min_W']=float(r[:,5].min());emit(o)
 if mode in ('phase','all'):
  m,z,dry,_,_,_=setup(2);q=mixed_state(m,z,dry,'island');r,o=runner('local_mixed_phase_audit',q,m,p,z,600.,high=True,audit_phase=True);emit(o)
