"""Actual Q66 moist hydrostatic sphere + actual Q45 finite surface source.
No prescribed wind, no added heat or airborne seed, no IX."""
from pathlib import Path
import math,json,sys,importlib.util
from dataclasses import replace
import numpy as np
P=Path(__file__).resolve().parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q66=load('q77_q66',P.parent/'Q-66/sphere/core.py')
ground=load('q77_ground',P.parent/'Q-45/warm-column/model.py')
Q59=json.loads((P.parent/'Q-59/results.json').read_text())
p=q66.Parameters(R=Q59['dryR'],Tmin=155.,Tmax=310.)
RADIUS=Q59['radiusM'];CS=40000.;CD=200000.;K=3e-7;SETTLE=1e-5
SENS=.2;COND=.5
def setup(scenario='warm',wfrac=.1):
 if scenario not in ('warm','cold_contact') or not math.isfinite(wfrac) or not 0<=wfrac<=1:raise ValueError('finite scenario')
 m=q66.Mesh(2,RADIUS)
 with np.load(P.parent/'Q-53/mesh-320.npz') as src,np.load(P.parent/'Q-59/terrain-320.npz') as terr:
  assert np.array_equal(m.xyz,src['xyz']) and np.array_equal(m.area,src['meshArea'])
  assert np.array_equal(m.xyz,terr['xyz']) and np.array_equal(m.area,terr['meshArea'])
  j=1 if scenario=='warm' else 0
  dry=terr['dryMassKgM2'][j].copy();W=src['coefficientPerExactCellArea']*1600*.5*wfrac;support=src['validSupportFraction'].copy()
  ref=Q59['sourceGrid'][j];T=ref['TK'];z=-ref['Hm']*np.log(p.g*dry/ref['referenceSeaLevelPa'])
 # Exact effective terrain associated with observed-remapped dry mass as in Q66.
 q=q66.state(dry,T,0.,0.,0.,m,p,z)
 # Cold case is finite conditional initial thermal disequilibrium only.
 Ts=Q59['sourceGrid'][1]['TK'] if scenario=='cold_contact' else T
 s=ground.surface_state(W,Ts,Ts,m,p,CS,CD)
 return m,z,q,s,support,T,Ts
def jbase(m,p):
 return p.rotation*m.radius**2*(m.xyz[:,0]**2+m.xyz[:,1]**2)
def jrel(m,mom):return m.radius*(m.xyz[:,0]*mom[:,1]-m.xyz[:,1]*mom[:,0])
def local_book(q,s,z,m,p,wall):
 return np.column_stack((q[:,0]-q[:,5],q[:,5]+s[:,0],q[:,4]+s[:,1]+s[:,2]+p.g*z*s[:,0],q66.j_density(q,m,p)+jbase(m,p)*s[:,0]+s[:,3]+wall))
def inventory(q,s,z,m,p,wall):
 return m.area@local_book(q,s,z,m,p,wall)
def source(q,s,z,m,p,h,k=K,settle=SETTLE,thermal_contact=True):
 if not all(math.isfinite(x) and x>=0 for x in (h,k,settle)):raise ValueError('finite surface step')
 before=local_book(q,s,z,m,p,np.zeros(m.n))
 # Q45 thermal/KE book strips local potential for exchange and restores it
 # using new atmospheric mass. Ground water potential included separately.
 qt=q66.thermal(q,z,p)
 r,ss,f=ground.exchange(qt,s,m,p,h,CS,CD,k,settle)
 # Actual Q45 donor H, KE and momentum; record independent shared signed mass/E/J.
 net=f['ice_settled']+f['liquid_settled']+f['grant']
 adv=f['condensate_energy']+f['vapour_energy']
 mass_error=float(np.max(abs(r[:,0]-qt[:,0]+net)))
 thermal_error=float(np.max(abs(r[:,4]-qt[:,4]+adv)))
 rel_source=ss[:,3]-s[:,3];momerr=float(np.max(abs(rel_source-jrel(m,qt[:,1:4]-r[:,1:4]))/np.maximum(1.,abs(rel_source))))
 # Coupled finite thermal transfer uses existing Q45/Q55 coefficients, no imposed heating.
 T=ground.temperatures(r,p);Ts,Td,_=ground.surface_decode(ss,p,CS,CD)
 H=SENS*(Ts-T) if thermal_contact else np.zeros(m.n)
 G=COND*(Ts-Td) if thermal_contact else np.zeros(m.n)
 r[:,4]+=h*H;ss[:,1]-=h*(H+G);ss[:,2]+=h*G
 r[:,4]+=p.g*z*r[:,0];r=q66.phase(r,p,z)
 q66.quantities(r,p,z);ground.surface_decode(ss,p,CS,CD)
 after=local_book(r,ss,z,m,p,np.zeros(m.n));res=after-before
 return r,ss,dict(net=net,adv=adv,evaporated=f['evaporated'],deposited=f['deposited'],ice_settled=f['ice_settled'],liquid_settled=f['liquid_settled'],H=h*H,G=h*G,
   localResidual=np.max(abs(res),axis=0),massError=mass_error,thermalError=thermal_error,momRelError=momerr,relJsource=rel_source)
def summary(q,s,z,m,p,wall):
 sig,u,T,P,w,v,d,i,C,R,L=q66.quantities(q,p,z);Ts,Td,Ls=ground.surface_decode(s,p,CS,CD);a=m.area;A=a.sum()
 return dict(dryKg=float(a@d),atmosWaterKg=float(a@w),vaporKg=float(a@v),iceKg=float(a@i),liquidKg=float(a@L),surfaceWaterKg=float(a@s[:,0]),surfaceLiquidKg=float(a@Ls),
  rmsWind=float(np.sqrt(a@np.sum(u*u,axis=1)/A)),maxWind=float(np.max(np.linalg.norm(u,axis=1))),minTK=float(T.min()),maxTK=float(T.max()),surfaceMinTK=float(Ts.min()),surfaceMaxTK=float(Ts.max()),
  pressureMinPa=float(p.g*sig.min()),pressureMaxPa=float(p.g*sig.max()),atmosJ=float(a@q66.j_density(q,m,p)),groundWaterJ=float(a@(jbase(m,p)*s[:,0]+s[:,3])),wallTorqueJ=float(a@wall),
  kineticJ=float(a@(.5*sig*np.sum(u*u,axis=1))),maxSurfaceLiquidKgM2=float(Ls.max()))
def run(scenario='warm',wfrac=.1,seconds=1800,dt=300,dynamics=True,k=K,settle=SETTLE):
 if not all(math.isfinite(x) for x in (seconds,dt,k,settle)) or seconds<0 or dt<=0 or min(k,settle)<0:raise ValueError('finite controls')
 m,z,q,s,support,T0,Ts0=setup(scenario,wfrac);wall=np.zeros(m.n);q0=q.copy();s0=s.copy()
 b0=inventory(q,s,z,m,p,wall);initial=summary(q,s,z,m,p,wall)
 Jscale=max(1.,abs(b0[3]));a=m.area;scale=np.maximum(1.,abs(b0))
 flows={x:0. for x in ('evaporated','deposited','ice_settled','liquid_settled','H','G','relJsource','net','adv')}
 src_acc={x:np.zeros(m.n) for x in flows}
 stats=dict(stages=0,retries=0,entropyChecked=0,entropySkipped=0,entropyMin=None,maxDonor=0.,maxSharedScatterRelative=0.,maxTorqueScatterRelative=0.,maxSourceMomRelative=0.,maxSourceMassKgM2=0.,maxSourceThermalJm2=0.)
 maxr=np.zeros(4);localmax=np.zeros(4);torque=0.;peakice=0.;peakwind=0.;t=0.;history=[]
 def fields(x):
  return np.column_stack((x[:,0],x[:,4],x[:,5],x[:,6],q66.j_density(x,m,p),x[:,0]-x[:,5],x[:,5]-x[:,6]-x[:,7],x[:,7]))
 def cb(**r):
  nonlocal wall
  old,raw,F,h=r['old'],r['raw'],r['flux'],r['dt']
  step=m.accumulate(-F,F)*h/a[:,None];step[:,1]+=r['heat']*h;step[:,4]+=h*r['j_source']
  l0,l1=fields(old),fields(raw);err=float(np.max(abs(l1-l0-step)/np.maximum(1.,np.maximum(abs(l0),abs(l1)))))
  stats['maxSharedScatterRelative']=max(stats['maxSharedScatterRelative'],err)
  js=m.accumulate(r['j_face_left'],-r['j_face_right'])/a
  stats['maxTorqueScatterRelative']=max(stats['maxTorqueScatterRelative'],float(np.max(abs(js-r['j_source'])/np.maximum(1.,abs(js)))))
  assert np.array_equal(raw[:,:6],r['final'][:,:6]) and err<1e-10
  wall-=h*r['j_source'];stats['stages']+=1
 while t<seconds:
  h=min(dt,seconds-t)
  q,s,r=source(q,s,z,m,p,h,k,settle)
  for name in flows:
   flows[name]+=float(a@r[name]);src_acc[name]+=r[name]
  localmax=np.maximum(localmax,r['localResidual'])
  stats['maxSourceMomRelative']=max(stats['maxSourceMomRelative'],r['momRelError'])
  stats['maxSourceMassKgM2']=max(stats['maxSourceMassKgM2'],r['massError'])
  stats['maxSourceThermalJm2']=max(stats['maxSourceThermalJm2'],r['thermalError'])
  if dynamics:
   q,log=q66.run(q,z,m,p,h,active=True,dtmax=h,on_flux=cb,entropy_guard=True)
   torque+=log['terrain_torque_Nms'];stats['retries']+=log['retries'];stats['entropyChecked']+=log['entropy_checked_steps'];stats['entropySkipped']+=log['entropy_skipped_active']
   if log['entropy_step_min'] is not None:stats['entropyMin']=log['entropy_step_min'] if stats['entropyMin'] is None else min(stats['entropyMin'],log['entropy_step_min'])
   stats['maxDonor']=max(stats['maxDonor'],max(log['gross_donor_max_total_dry_vapour_ice_liquid']))
  t+=h;now=inventory(q,s,z,m,p,wall);maxr=np.maximum(maxr,abs(now-b0)/scale)
  diag=summary(q,s,z,m,p,wall);peakice=max(peakice,diag['iceKg']);peakwind=max(peakwind,diag['maxWind'])
  history.append(dict(time=t,**diag))
 flows['potentialSource']=float(a@(p.g*z*src_acc['net']))
 flows['baseJsource']=float(a@(jbase(m,p)*src_acc['net']))
 final=summary(q,s,z,m,p,wall);b=inventory(q,s,z,m,p,wall)
 return dict(scenario=scenario,wfrac=wfrac,seconds=seconds,dt=dt,dynamics=dynamics,k=k,settle=settle,TairInitial=T0,TgroundInitial=Ts0,
  initialBook=b0.tolist(),finalBook=b.tolist(),globalResidualRelative=(abs(b-b0)/scale).tolist(),maxGlobalResidualRelative=maxr.tolist(),maxLocalSourceAbsoluteResidual=localmax.tolist(),
  stats=stats,flows=flows,terrainTorqueFromQ66=torque,terrainWallJ=float(a@wall),terrainTorqueResidualRelative=abs(torque+float(a@wall))/max(1.,abs(torque),abs(float(a@wall))),terrainTorqueResidualToTotalJ=abs(torque+float(a@wall))/Jscale,
  peakIceKg=peakice,peakWind=peakwind,initial=initial,final=final,history=history,
  unknownFinalWaterKg=float(a[support==0]@(q[:,5]+s[:,0])[support==0]),
  spatial={k:v.tolist() for k,v in dict(q0=q0,s0=s0,q=q,s=s,z=z,wallJ=wall,support=support,**{'src_'+k:v for k,v in src_acc.items()}).items()})
