"""Actual Q59 terrain + Q72 conserved q8 tests, independent callback scatter."""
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
 stats=dict(stages=0,scatter=0.,torque_stage=0.,torque_rate_max_abs=0.,raw_phase_conserved=True,min_alpha_gain=1e99,face_relation=0.,min_alpha=1.,local_entropy_repaired=0)
 def col(x):return np.column_stack((x[:,0],x[:,4],x[:,5],x[:,6],j_density(x,m,p),x[:,0]-x[:,5],(x[:,5]-x[:,6])-x[:,7],x[:,7]))
 def cb(**r):
  q0,raw,final,F,dt=r['old'],r['raw'],r['final'],r['flux'],r['dt'];f=np.zeros((m.n,8));np.add.at(f,m.l,-F);np.add.at(f,m.r,F);f*=dt/m.area[:,None];f[:,1]+=r['heat']*dt;f[:,4]+=dt*r['j_source']
  a,b=col(q0),col(raw);e=float(np.max(abs(b-a-f)/np.maximum(1,np.maximum(abs(a),abs(b)))));stats['scatter']=max(stats['scatter'],e);assert e<1e-10
  a0=r['low_raw'];b0=r['low_final'];assert np.array_equal(a0[:,:6],b0[:,:6]);quantities(b0,p,z)
  face=r['low_flux']+r['alpha'][:,None]*(r['high_flux']-r['low_flux']);e=float(np.max(abs(face-F)/np.maximum(1,np.maximum(abs(r['low_flux']),abs(r['high_flux'])))));stats['face_relation']=max(stats['face_relation'],e);assert e<1e-10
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
if __name__=='__main__':
 import sys
 mode=sys.argv[1] if len(sys.argv)>1 else 'all'
 if mode in ('terrain','all'):
  for lev in ((int(sys.argv[2]),) if len(sys.argv)>2 else (2,3)):
   m,z,dry,zmean,alt,source=setup(lev)
   for name,q in [('dry_effective_rest',state(dry,T0,0.,0.,0.,m,p,z)),('moist_effective_rest',hydro(m,z,.001))]:
    for high in (False,True):
     r,o=runner(name,q,m,p,z,88775.,high=high);o['terrain_sha']=source;emit(o)
   q=hydro(m,z,.001);flat=state(q[:,0],T0,q[:,5],q[:,6],0,m,p,0.)
   for high in (False,True):
    r,o=runner('moist_flat_same_stock',flat,m,p,np.zeros(m.n),3600.,high=high);emit(o)
    for eps in (.001,.01):emit(accel(perturb(q,m,eps),m,p,z,eps,.001,high))
    r,o=runner('moist_pressure_perturbation',perturb(q,m,.01),m,p,z,3600.,high=high);emit(o)
 if mode in ('contact','all'):
  # Analytically balanced rotating contact on latitude-only terrain,
  # not a false claim of exact rotating equilibrium on irregular MOLA.
  for lev,sec in [(2,88775.),(3,88775./4)]:
   m=Mesh(lev,J['radiusM']);x,y,zz=m.xyz.T;z=6000*(zz*zz-.5);U=12.;Tref=225.;f0=.0002;ampl=.00012;re=p.R*(1-f0)+p.Rv*f0;A=(.5*U*U+p.rotation*m.radius*U)/(re*Tref)
   s=170*np.exp(A*(1-zz*zz)-p.g*z/(re*Tref));P=s*re*Tref;u=U*np.cross([0,0,1.],m.xyz);fstart=f0+ampl*x;w=s*fstart;T=P/(p.R*(s-w)+p.Rv*w);q=state(s,T,w,w,0,m,p,z,u)
   ang=U*sec/m.radius;exact=f0+ampl*(x*np.cos(ang)+y*np.sin(ang));avg=lambda v:float(m.area@v/m.area.sum())
   for high in (False,True):
    r,o=runner('axisymmetric_terrain_contact',q,m,p,z,sec,high=high);ss,uu,TT,PI,*_=quantities(r,p,z);o.update(variance_ratio=variance(r,m)/variance(q,m),exact_L1=avg(abs(r[:,5]/r[:,0]-exact)),rms_wind_error=avg(np.sum((uu-u)**2,axis=1))**.5,pressure_L1_relative=avg(abs(PI-P))/avg(P));emit(o)
 if mode in ('gauge','all'):
  m,z,dry,_,_,_=setup(2);q=perturb(hydro(m,z,.001),m,.01);ref,ri=run(q,z,m,p,3600.)
  for dz,href in [(1e5,0.),(0.,2.31234567e6),(-1e5,7e6),(1e5,-7e6)]:
   pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];rr,li=run(a,z+dz,m,pg,3600.);rr[:,4]-=p.g*dz*rr[:,0]+href*rr[:,5]
   emit(dict(test='datum_href_gauge',dz=dz,href=href,steps=[ri['steps'],li['steps']],alpha=[ri['mean_alpha'],li['mean_alpha']],retries=[ri['retries'],li['retries']],max_relative=float(np.max(abs(rr-ref)/np.maximum(1,abs(ref)))),max_mass=float(np.max(abs(rr[:,0]-ref[:,0]))),max_water=float(np.max(abs(rr[:,5]-ref[:,5]))),max_wind=float(np.max(np.linalg.norm(quantities(rr,p,z)[1]-quantities(ref,p,z)[1],axis=1))),max_T=float(np.max(abs(quantities(rr,p,z)[2]-quantities(ref,p,z)[2]))),max_E=float(np.max(abs(rr[:,4]-ref[:,4]))),max_torque_delta=abs(li['terrain_torque_Nms']-ri['terrain_torque_Nms'])))
 if mode in ('mixed','all'):
  m,z,dry,_,_,_=setup(2);x,y,zz=m.xyz.T;T=thermo.TM+4*x;w=250+30*zz;s=dry+w;v=np.empty(m.n)
  for kind,mask in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:v[mask]=thermo.th.sat_v(T[mask],s[mask],w[mask],p,kind)
  l=np.where(T>thermo.TM,w-v,0.);u=12*np.cross([0,0,1.],m.xyz);q=state(s,T,w,v,l,m,p,z,u)
  for high in (False,True):
   r,o=runner('mixed_actual_terrain',q,m,p,z,3600.,high=high,audit_phase=True);o['variance_ratio']=variance(r,m)/variance(q,m)
   if not high:ref=r.copy()
   else:o['bitwise_low']=bool(np.array_equal(ref,r));assert o['bitwise_low'] and o['ledger']['high_skipped_condensed_steps']==o['ledger']['steps']
   emit(o)
  w=np.where(x>0,w,0.);s=dry+w
  for kind,mask in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:v[mask]=thermo.th.sat_v(T[mask],s[mask],w[mask],p,kind)
  l=np.where(T>thermo.TM,w-v,0.);q=state(s,T,w,v,l,m,p,z,u)
  for high in (False,True):
   r,o=runner('mixed_exact_zero_terrain',q,m,p,z,1800.,high=high,audit_phase=True);o['variance_ratio']=variance(r,m)/variance(q,m)
   if not high:ref=r.copy()
   else:o['bitwise_low']=bool(np.array_equal(ref,r));assert o['bitwise_low'] and o['ledger']['high_skipped_condensed_steps']==o['ledger']['steps']
   emit(o)
 if mode in ('counter','all'):
  # Known Q60 frozen negative counter, now actual flat Q72 correspondence.
  m=Mesh(3);pp=Parameters(Tmin=155,Tmax=310);fw=.0002;U=20.;T=210.;re=pp.R*(1-fw)+pp.Rv*fw;A=(.5*U*U+pp.rotation*m.radius*U)/(re*T)
  x,y,zz=m.xyz.T;s=170*np.exp(A*(1-zz*zz))*(1+.01*x);u=U*np.cross([0,0,1.],m.xyz);z=np.zeros(m.n);q=state(s,T,s*fw,s*fw,0,m,pp,z,u)
  for high,guard in [(False,True),(True,False),(True,True)]:
   for cap in (np.inf,30.):
    r,o=runner('flat_frozen_entropy_counter',q,m,pp,z,3600.,high=high,active=False,entropy_guard=guard,dtmax=cap);o['entropy_change']=q60.entropy_delta(thermal(q,z,pp),thermal(r,z,pp),m.area,pp);emit(o)
