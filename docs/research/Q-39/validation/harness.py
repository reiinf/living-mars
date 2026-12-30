"""Independent Q39 synthetic benchmark + stage-local conservation oracle."""
from pathlib import Path
import sys,time,json,math,importlib.util,argparse,inspect,hashlib,os
import numpy as np
from dataclasses import replace
from scipy.special import erf,erfi
ROOT=Path(__file__).resolve().parents[2]
R=3389500.; O=7.088e-5; T0=210.; SOL=88775.; U=20.; G=3.71; P0=636.
def module(path,name):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
def norms(m,a):
 return math.sqrt(float(m.area@(a*a))/sum(m.area))
def pools(m,p,q,z,api):
 s,u,t,_=api.vars(q,p,z)
 k=.5*s*np.sum(u*u,axis=1); sm=float(m.area@s)/sum(m.area)
 # log1p and stable expressions for small relative perturbations
 da=(s-sm)/sm; dt=(t-T0)/T0
 a=k+s*p.cp*T0*(dt-np.log1p(dt))+p.R*T0*sm*((1+da)*np.log1p(da)-da)
 ent=s*(p.cp*np.log(t/T0)-p.R*np.log(s/sm))
 return dict(mass=float(m.area@s),energy=float(m.area@q[:,4]),K=float(m.area@k),I=float(m.area@(s*p.cp*t)),G=float(m.area@(s*p.g*z)),available=float(m.area@a),entropy=float(m.area@ent),
   windJ=float(m.area@(m.radius*np.cross(m.xyz,q[:,1:4])[:,2])),absJ=float(m.area@(m.radius*np.cross(m.xyz,q[:,1:4])[:,2]+p.rotation*m.radius**2*s*(1-m.xyz[:,2]**2))))
class Audit:
 def __init__(self,m,q):
  self.m=m
  self.conc=np.vstack([.001+.0009*np.sin(4*m.xyz[:,2]),np.full(m.n,.25)])
  self.ext=self.conc*q[:,0]*m.area; self.initial=self.ext.sum(axis=1);self.mfinal=q[:,0]*m.area
  self.mean=self.initial[0]/self.mfinal.sum(); self.var0=float(self.mfinal@((self.conc[0]-self.mean)**2)/self.mfinal.sum())
  self.n=0; self.j_checked=0; self.heat=0.;self.metric_J=0.;self.drag_J=0.; self.max={k:0. for k in ['stage_mass1','stage_mass2','stage_energy1','stage_energy2','tracer_error','constant_error','donor_fraction','local_J1','local_J2']}
  self.min_inventory=float(self.ext.min())
 def div(self,F):
  m=self.m;d=np.zeros(m.n);np.add.at(d,m.l,-F);np.add.at(d,m.r,F);return d
 def stage(self,mass,inv,F,dt):
  m=self.m; donor=np.where(F>=0,m.l,m.r); recip=np.where(F>=0,m.r,m.l); h=np.abs(F)*dt; outgoing=np.zeros(m.n);np.add.at(outgoing,donor,h)
  self.max['donor_fraction']=max(self.max['donor_fraction'],float(np.max(outgoing/mass)))
  if np.any(outgoing>mass) or np.any(mass<=0) or not np.isfinite(inv).all():raise ValueError('invalid donor stage')
  result=inv*(1-outgoing/mass); ratio=inv/mass
  for k in range(len(result)): np.add.at(result[k],recip,h*ratio[k,donor])
  if result.min()<0:raise ValueError('negative tracer')
  self.min_inventory=min(self.min_inventory,float(result.min()));return result
 def __call__(self,old_sigma,stage1_sigma,final_sigma,mass_flux1,mass_flux2,dt,mesh,
               energy_flux1=None,energy_flux2=None,heat1=None,heat2=None,
               old_energy=None,stage1_energy=None,final_energy=None,**extra):
  if mesh.n!=self.m.n or dt<=0 or not np.isfinite(dt):raise ValueError('wrong mesh/step')
  area=mesh.area; m0,m1,mf=[x*area for x in (old_sigma,stage1_sigma,final_sigma)]
  pred1=m0+dt*self.div(mass_flux1); pred2=m0+.5*dt*self.div(mass_flux1+mass_flux2)
  x1=self.stage(m0,self.ext,mass_flux1,dt);x2=self.stage(m1,x1,mass_flux2,dt);self.ext=.5*(self.ext+x2);self.mfinal=mf
  di={'stage_mass1':float(np.max(abs(pred1-m1)/m0)),'stage_mass2':float(np.max(abs(pred2-mf)/m0)),
      'tracer_error':max(float(np.max(abs(v.sum(axis=1)-self.initial)/self.initial)) for v in (x1,x2,self.ext)),
      'constant_error':max(float(np.max(abs(v[1]/mass-.25))) for v,mass in ((x1,m1),(x2,2*mf-m0),(self.ext,mf)))}
  if energy_flux1 is not None:
   e0,e1,ef=[x*area for x in (old_energy,stage1_energy,final_energy)]
   h1,h2=heat1*area,heat2*area
   pe1=e0+dt*(self.div(energy_flux1)+h1);pe2=e0+.5*dt*(self.div(energy_flux1+energy_flux2)+h1+h2)
   di.update(stage_energy1=float(np.max(abs(pe1-e1)/np.maximum(abs(e0),1.))),stage_energy2=float(np.max(abs(pe2-ef)/np.maximum(abs(e0),1.))))
   self.heat+=float(.5*dt*np.sum(h1+h2))
  else:raise ValueError('independent audit requires stage-local energy flux')
  # If an implementation explicitly supplies J flux/source, verify identically:
  if {'old_j','stage1_j','final_j','j_flux1','j_flux2','j_source1','j_source2'} <= extra.keys():
   self.j_checked+=1
   j0,j1,jf=[np.asarray(extra[k])*area for k in ('old_j','stage1_j','final_j')]
   jpred1=j0+dt*(self.div(extra['j_flux1'])+extra['j_source1']*area)
   jpred2=j0+.5*dt*(self.div(extra['j_flux1']+extra['j_flux2'])+(extra['j_source1']+extra['j_source2'])*area)
   scale=np.maximum(abs(j0),max(1.,np.max(abs(j0)))*1e-8)
   di.update(local_J1=float(np.max(abs(jpred1-j1)/scale)),local_J2=float(np.max(abs(jpred2-jf)/scale)))
  for k,v in di.items():self.max[k]=max(self.max[k],v)
  self.n+=1
 def jflux(self,old_j,stage1_j,final_j,j_flux1,j_flux2,j_source1,j_source2,dt,mesh,drag_j1=None,drag_j2=None):
  # Q39's *separate* J-stage callback includes both local drag half steps.
  area=mesh.area; j0,j1,jf=[np.asarray(x)*area for x in (old_j,stage1_j,final_j)]
  d1=np.zeros_like(j0) if drag_j1 is None else drag_j1*area
  d2=np.zeros_like(j0) if drag_j2 is None else drag_j2*area
  s1=j_source1*area;s2=j_source2*area
  pred1=j0+d1+dt*(self.div(j_flux1)+s1)
  pred2=j0+d1+.5*dt*(self.div(j_flux1+j_flux2)+s1+s2)+d2
  scale=np.maximum(abs(j0),max(1.,np.max(abs(j0)))*1e-8)
  self.max['local_J1']=max(self.max['local_J1'],float(np.max(abs(pred1-j1)/scale)))
  self.max['local_J2']=max(self.max['local_J2'],float(np.max(abs(pred2-jf)/scale)))
  self.metric_J+=float(.5*dt*np.sum(s1+s2));self.drag_J+=float(np.sum(d1+d2))
  self.j_checked+=1
 def summary(self):
  maxima=dict(self.max)
  if not self.j_checked:maxima.update(local_J1=None,local_J2=None)
  conc=self.ext[0]/self.mfinal
  variance=float(self.mfinal@((conc-self.mean)**2)/self.mfinal.sum())
  return dict(steps=self.n,J_flux_checked_steps=self.j_checked,heat_J=self.heat,metric_J_Nms=self.metric_J,drag_J_Nms=self.drag_J,min_inventory=self.min_inventory,tracer_min_ratio=float(conc.min()),tracer_max_ratio=float(conc.max()),tracer_variance_ratio=variance/self.var0,max_tracer_ratio_change=float(np.max(abs(conc-self.conc[0]))),**maxima)
def initial(api,m,p,case,speed=U,temp=T0):
 z=np.zeros(m.n);x=m.xyz[:,2];A=(speed**2+2*p.rotation*R*speed)/(2*p.R*temp)
 if case=='rest':
  z=6000*m.xyz[:,0]-3000*x
  s=np.exp(-p.g*(z-z.min())/(p.R*temp));s*=P0/p.g*m.area.sum()/(m.area@s)
  u=np.zeros_like(m.xyz)
 else:
  norm=(np.sqrt(np.pi)*erf(np.sqrt(A))/(2*np.sqrt(A)) if A>1.e-12 else np.sqrt(np.pi)*erfi(np.sqrt(-A))/(2*np.sqrt(-A)) if A< -1.e-12 else 1.)
  s=P0/p.g*np.exp(-A*x*x)/norm;u=speed*np.cross([0,0,1.],m.xyz)
 if case=='perturb':
  # Compact temperature anomaly, not part of analytical equilibrium.
  temp=temp+20*np.exp(-((m.xyz[:,0]-.9)**2+m.xyz[:,1]**2+m.xyz[:,2]**2)/.08)
 return api.state(s,temp,m,p,u,z),z
def bench(api,l,days,case,extra,speed=U,temp=T0,checkpoint=None,resume=None):
 m=api.Mesh(l,R);p=api.Parameters();q0,z=initial(api,m,p,case,speed,temp);q=q0.copy()
 s0,u0,t0,_=api.vars(q0,p,z); b=pools(m,p,q0,z,api);audit=Audit(m,q0)
 start=time.process_time();steps=0;heat=0.;terrain=drag=0.;completed=0;cpu_previous=0.
 core_sha=hashlib.sha256(Path(api.__file__).read_bytes()).hexdigest()
 config=dict(cells=m.n,case=case,speed=speed,temp=temp,extra=extra,core_sha256=core_sha)
 if resume:
  with np.load(resume,allow_pickle=False) as save:
   meta=json.loads(str(save['meta']))
   if meta['config']!=config or not np.array_equal(save['xyz'],m.xyz) or not np.array_equal(save['area'],m.area):raise ValueError('resume configuration or mesh mismatch')
   q=save['q'].copy();audit.ext=save['tracer'].copy();audit.mfinal=q[:,0]*m.area
  completed=meta['completed'];cpu_previous=meta['cpu_s'];steps=meta['steps'];heat=meta['heat'];terrain=meta['terrain'];drag=meta['drag']
  audit.n=meta['audit_n'];audit.j_checked=meta['audit_j_checked'];audit.heat=meta['audit_heat'];audit.metric_J=meta['metric_J'];audit.drag_J=meta['audit_drag_J'];audit.min_inventory=meta['min_inventory'];audit.max=meta['maxima']
  if completed>=days:raise ValueError('target must be after checkpoint')
 x=m.xyz[:,0]-m.area@m.xyz[:,0]/sum(m.area);y=m.xyz[:,1]-m.area@m.xyz[:,1]/sum(m.area)
 for day in range(completed+1,days+1):
  offset=(day-1)*SOL
  hf=(lambda t: .1+2*(x*np.cos(2*np.pi*(t+offset)/SOL)+y*np.sin(2*np.pi*(t+offset)/SOL))) if case=='forced' else None
  opts=dict(extra)
  if case!='rest' and 'on_jflux' in inspect.signature(api.run).parameters:opts['on_jflux']=audit.jflux
  q,info=api.run(q,z,m,p,SOL,on_flux=audit,heat=hf,**opts);steps+=info['steps'];heat+=info.get('heat_J',0.)
  terrain+=info.get('axial_terrain_Nms',0.);drag+=info.get('axial_drag_Nms',0.)
  a=pools(m,p,q,z,api);s,u,t,_=api.vars(q,p,z)
  d={k:a[k]-b[k] for k in a}
  row=dict(case=case,initial_speed=speed,initial_temperature=temp,cells=m.n,sols=day,steps=steps,cpu_s=cpu_previous+time.process_time()-start,core_sha256=core_sha,pool0=b,pool=a,
      mass_relative=d['mass']/b['mass'],energy_relative=(d['energy']-audit.heat)/b['energy'],independent_heat_difference=(heat-audit.heat)/b['energy'],analytic_heat_difference=(audit.heat-(.1*sum(m.area)*day*SOL if case=='forced' else 0.))/b['energy'],
      wind_J_relative=d['windJ']/b['windJ'] if b['windJ'] else None,abs_J_relative=(d['absJ']-terrain-drag)/b['absJ'],independent_J_closure=(d['absJ']-audit.metric_J-audit.drag_J)/b['absJ'] if audit.j_checked else None,
      wind_rms=norms(m,np.linalg.norm(u-u0,axis=1)),density_rms=norms(m,(s-s0)/s0),
      T_rms=norms(m,t-t0),pressure_rms_Pa=norms(m,p.g*(s-s0)),Tmin=float(t.min()),Tmax=float(t.max()),min_sigma=float(s.min()),rest_density_max=float(np.max(abs((s-s0)/s0))),speed_max=float(np.max(np.linalg.norm(u,axis=1))),
      A_relative=d['available']/b['available'] if b['available'] else None,A_delta_J=d['available'],S_delta_J_K=d['entropy'],entropy_identity_residual=(d['available']+T0*d['entropy']-d['energy']+d['G'])/b['energy'],K_relative=d['K']/b['K'] if b['K'] else None,source_terrain_Nms=terrain,source_drag_Nms=drag,
      last_info=info,audit=audit.summary())
  if not np.isfinite(q).all() or row['Tmin']<=0 or row['min_sigma']<=0:raise ValueError('invalid result')
  print(json.dumps(row,allow_nan=False),flush=True)
  if checkpoint:
   cp=Path(checkpoint);tmp=cp.with_name(cp.name+'.tmp.npz')
   meta=dict(config=config,completed=day,cpu_s=row['cpu_s'],steps=steps,heat=heat,terrain=terrain,drag=drag,audit_n=audit.n,audit_j_checked=audit.j_checked,audit_heat=audit.heat,metric_J=audit.metric_J,audit_drag_J=audit.drag_J,min_inventory=audit.min_inventory,maxima=audit.max)
   np.savez(tmp,q=q,tracer=audit.ext,xyz=m.xyz,area=m.area,meta=json.dumps(meta));os.replace(tmp,cp)
def acoustic(api,l,phase,extra):
 m=api.Mesh(l,R);p=replace(api.Parameters(),rotation=0.);s=170.;x=m.xyz[:,0];eps=1e-5
 w=np.sqrt(2*p.gamma*p.R*T0)/R;t=phase/w
 q0=api.state(s*(1+eps*x),T0*(1+eps*x)**(p.gamma-1),m,p)
 q,info=api.run(q0,np.zeros(m.n),m,p,t,**extra);ss,u,tt,P=api.vars(q,p)
 den=eps*x*np.cos(phase);vel=-p.gamma*p.R*T0*eps*np.sin(phase)/(w*R)*(np.array([1.,0,0])-x[:,None]*m.xyz)
 return dict(cells=m.n,phase=phase,density_L1=float(m.area@abs(ss/s-1-den)/(m.area@abs(den))),velocity_L1=float(m.area@np.linalg.norm(u-vel,axis=1)/(m.area@np.linalg.norm(vel,axis=1))),info=info)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('api');p.add_argument('level',type=int);p.add_argument('sols',type=int);p.add_argument('case',choices=['steady','rest','forced','acoustic','perturb']);p.add_argument('--speed',type=float,default=U);p.add_argument('--temperature',type=float,default=T0);p.add_argument('--options',default='{}');p.add_argument('--checkpoint');p.add_argument('--resume');a=p.parse_args()
 api=module(Path(a.api).resolve(),'under_test');extra=json.loads(a.options)
 if a.case=='acoustic':
  for phase in (.6,2*np.pi+.6):print(json.dumps(acoustic(api,a.level,phase,extra)),flush=True)
 else:bench(api,a.level,a.sols,a.case,extra,a.speed,a.temperature,a.checkpoint,a.resume)
