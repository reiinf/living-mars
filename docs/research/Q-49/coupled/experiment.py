"""Actual mixed Q49 horizontal Euler + Q45 finite water source, internal heat only.
No wet optical extrapolation; no atmospheric radiation or real precipitation.
"""
from pathlib import Path
import sys,importlib.util,numpy as np,json,hashlib,time
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
column=load('q49_actual_q45_source',ROOT/'Q-45/warm-column/model.py')
P=column.backend().Parameters(Tmin=155,Tmax=310);Tm=column.Tm;Cs=4e4;Cd=2e5
corepath=HERE.parent/'sphere/core.py';core=None

def initial(m,p):
 x,y,z=m.xyz.T;d=(16000+250*x)/p.g
 # Near-triple cold band within broader ±2.5K gradient, seeded tiny finite ice.
 # No phase event imposed. Driver sees one initial thermal state and finite stocks only.
 near=(x<=.001)&(x>-.45);T=Tm+2.5*x;T=np.where(near,Tm-.002,T)
 C=np.where(near,.005, .020+.005*z)
 es=np.array([column.psat(t) for t in T]);B=p.g*p.Rv*(d+C)-es*p.Rv
 V=2*es*p.R*d/(B+np.sqrt(B*B+4*p.g*p.Rv*es*p.R*d));W=V+C;L=np.where(T>Tm,W-V,0.)
 q=column.state(d+W,T,W,V,L,m,p);q,T=column.phase(q,p)
 s=column.surface_state(1.5+.2*z,Tm+2*x+np.where(near,6.,0.),Tm+1.*y,m,p,Cs,Cd)
 return q,s,np.where(near)[0]

def cell_ledger(q,s,m,p):
 J=column.cold.horiz.j_density(q[:,:7],m,p)+column.cold.jbase(m,p)*s[:,0]+s[:,3]
 return np.column_stack((q[:,0]-q[:,5],q[:,5]+s[:,0],q[:,4]+s[:,1]+s[:,2],J))

def diagnose(q,s,m,p):
 A=m.area/m.area.sum();T,Ts,Td,Lf=column.check(q,s,m,p,Cs,Cd);I=q[:,5]-q[:,6]-q[:,7];L=q[:,7];W=q[:,5];V=q[:,6];u=q[:,1:4]/q[:,0,None]
 spread=lambda a:[float(np.min(a)),float(np.max(a))]
 return dict(T=spread(T),Ts=spread(Ts),Td=spread(Td),wind=spread(np.linalg.norm(u,axis=1)),dryPressure=spread((q[:,0]-W)*p.g),totalPressure=spread(q[:,0]*p.g),airWater=float(A@W),vapour=float(A@V),liquid=float(A@L),ice=float(A@I),surfaceWater=float(A@s[:,0]),surfaceLiquid=float(A@Lf),surfaceIce=float(A@(s[:,0]-Lf)),cold=int(np.sum(T<Tm-1e-8)),warm=int(np.sum(T>Tm+1e-8)),triple=int(np.sum(abs(T-Tm)<=1e-8)),mixed=int(np.sum((L>1e-10)&(I>1e-10))),W_variance=float(A@((W-A@W)**2)))

class Events:
 def __init__(self,m,p):
  self.m=m;self.p=p;self.counts={};self.first={};self.cells={};self.max_raw_phase=0.;self.max_phase_conserved=0.;self.face=0.;self.jface=0.;self.stages=0;self.t=0.;self.phase_stats={}
 def note(self,label,old,raw,final,time):
  T0=column.temperatures(old,self.p);T1=column.temperatures(final,self.p);I0=old[:,5]-old[:,6]-old[:,7];I1=final[:,5]-final[:,6]-final[:,7]
  dL=final[:,7]-raw[:,7];dI=I1-(raw[:,5]-raw[:,6]-raw[:,7]);dV=final[:,6]-raw[:,6]
  stats=self.phase_stats.setdefault(label,dict(cell_updates=0,max_abs_V=0.,max_abs_L=0.,max_abs_I=0.,raw_mixed=0,projected_mixed=0,triple_samples=0,area_mean_abs_V_sum=0.))
  stats['cell_updates']+=int(np.sum((abs(dV)+abs(dL)+abs(dI))>1e-10));stats['max_abs_V']=max(stats['max_abs_V'],float(np.max(abs(dV))));stats['max_abs_L']=max(stats['max_abs_L'],float(np.max(abs(dL))));stats['max_abs_I']=max(stats['max_abs_I'],float(np.max(abs(dI))));stats['raw_mixed']+=int(np.sum((raw[:,7]>1e-10)&(raw[:,5]-raw[:,6]-raw[:,7]>1e-10)));stats['projected_mixed']+=int(np.sum((final[:,7]>1e-10)&(I1>1e-10)));stats['triple_samples']+=int(np.sum(abs(T1-Tm)<=1e-8));stats['area_mean_abs_V_sum']+=float((self.m.area/self.m.area.sum())@abs(dV))
  self.max_raw_phase=max(self.max_raw_phase,float(np.max(abs(dV))),float(np.max(abs(dL))),float(np.max(abs(dI))))
  self.max_phase_conserved=max(self.max_phase_conserved,float(np.max(abs(final[:,:6]-raw[:,:6]))))
  cold=(T0<Tm-1e-8)&(I0>1e-10)&(old[:,7]<=1e-10);warm=(T0>Tm+1e-8)&(old[:,7]>1e-10)
  tests={'cold_to_mixed':cold&(abs(T1-Tm)<=1e-8)&(I1>1e-10)&(final[:,7]>1e-10)&(dL>1e-10),
         'cold_to_warm_liquid':cold&(T1>Tm+1e-8)&(final[:,7]>1e-10)&(dL>1e-10),
         'warm_to_mixed':warm&(abs(T1-Tm)<=1e-8)&(I1>1e-10)&(final[:,7]>1e-10)&(dI>1e-10),
         'warm_to_cold_ice':warm&(T1<Tm-1e-8)&(I1>1e-10)&(dI>1e-10),
         'triple_mixed_to_warm':(abs(T0-Tm)<=1e-8)&(I0>1e-10)&(old[:,7]>1e-10)&(T1>Tm+1e-8)&(dL>1e-10),
         'triple_mixed_to_cold':(abs(T0-Tm)<=1e-8)&(I0>1e-10)&(old[:,7]>1e-10)&(T1<Tm-1e-8)&(dI>1e-10)}
  for name,mask in tests.items():
   key=label+'_'+name;ids=np.flatnonzero(mask);self.counts[key]=self.counts.get(key,0)+len(ids);self.cells.setdefault(key,set()).update(int(i) for i in ids)
   samples=self.first.setdefault(key,[])
   for i in ids[:max(0,6-len(samples))]:
    samples.append(dict(cell=int(i),t=time,pre_T=float(T0[i]),post_T=float(T1[i]),pre_ice=float(I0[i]),pre_liquid=float(old[i,7]),raw_ice=float(raw[i,5]-raw[i,6]-raw[i,7]),raw_liquid=float(raw[i,7]),post_ice=float(I1[i]),post_liquid=float(final[i,7]),deltaV=float(dV[i]),deltaL=float(dL[i]),deltaI=float(dI[i]),sigma=float(final[i,0]),E=float(final[i,4]),W=float(final[i,5])))
 def callback(self,**r):
  q0,raw,final=r['old'],r['raw'],r['final'];m=self.m;p=self.p;dt=r['dt'];F=r['flux'];idx=[0,4,5,6,7];f=F[:,[0,1,2,3,7]]
  want=q0[:,idx]+dt*m.accumulate(-f,f)/m.area[:,None]
  # Explicit heat is not supplied in these experiments.
  self.face=max(self.face,float(np.max(abs(want-raw[:,idx])/np.maximum(1,abs(want)))))
  j0=column.cold.horiz.j_density(q0[:,:7],m,p);j1=column.cold.horiz.j_density(raw[:,:7],m,p);jwant=j0+dt*m.accumulate(-F[:,4],F[:,4])/m.area
  self.jface=max(self.jface,float(np.max(abs(jwant-j1)/np.maximum(1,abs(jwant)))))
  self.t+=dt;self.note('horizontal_phase',q0,raw,final,self.t);self.stages+=1
 def result(self):return dict(counts=self.counts,unique_cells={k:sorted(v) for k,v in self.cells.items()},samples=self.first,phase_stats=self.phase_stats,max_component_phase_delta=self.max_raw_phase,max_phase_conserved=self.max_phase_conserved,face_relative=self.face,Jface_relative=self.jface,stages=self.stages)

def run(q,s,m,p,seconds,dt,*,transport=True,water=True,internal_heat=True,k=3e-7,settle=1e-5):
 q,T=column.phase(q,p);s=s.copy();A=m.area/m.area.sum();initial=column.inventory(q,s,m,p);res=np.zeros(4);jscale=1.;sources=np.zeros(4);gross=np.zeros(4);hled=np.zeros(2);ev=Events(m,p);history=[];t=0.;steps=0;hs=0;first=diagnose(q,s,m,p);start=time.perf_counter()
 while t<seconds:
  h=min(dt,seconds-t);ev.t=t
  if transport:q,r=core.run(q,m,p,h/2,on_flux=ev.callback);hs+=r['steps']
  # Actual Q39 internal sensible+deep heat laws, applied to same finite Q45
  # reservoirs without running the invalid wet optical model. No SW/LW forcing.
  before=cell_ledger(q,s,m,p);q0=q.copy();T,Ts,Td,Lf=column.check(q,s,m,p,Cs,Cd)
  H=.2*(Ts-T) if internal_heat else np.zeros(m.n);G=.5*(Ts-Td) if internal_heat else np.zeros(m.n)
  q[:,4]+=h*H;s[:,1]-=h*(H+G);s[:,2]+=h*G;hled+=h*np.array([A@H,A@G]);raw=q.copy();q,T=column.phase(q,p);ev.note('source_heat_phase',q0,raw,q,t+h/2)
  old=q.copy();q,s,f=column.exchange(q,s,m,p,h,Cs,Cd,k if water else 0.,settle if water else 0.)
  # Actual Q45 exchange directly transfers suspended L/I and vapour. Reconstruct
  # a bookkeeping-only unprojected partition after both transfers, not raw T.
  # Final minus this partition is net local phase change across the two source projections.
  raw=q.copy();raw[:,6]=old[:,6]-f['grant'];raw[:,7]=old[:,7]-f['liquid_settled'];ev.note('source_exchange_net_phase',old,raw,q,t+h/2)
  after=cell_ledger(q,s,m,p);sources=np.maximum(sources,np.max(abs(after-before),axis=0));gross+=np.array([A@f[name] for name in ('ice_settled','liquid_settled','deposited','evaporated')])
  ev.t=t+h/2
  if transport:q,r=core.run(q,m,p,h/2,on_flux=ev.callback);hs+=r['steps']
  t+=h;steps+=1;res=np.maximum(res,abs(column.inventory(q,s,m,p)-initial));jscale=max(jscale,float(A@abs(column.cold.horiz.j_density(q[:,:7],m,p))),float(A@abs(column.cold.jbase(m,p)*s[:,0]+s[:,3])))
  if steps%10==0 or t==seconds:history.append(dict(t=t,**diagnose(q,s,m,p)))
 return q,s,dict(steps=steps,hsteps=hs,initial=first,final=diagnose(q,s,m,p),start_book=initial.tolist(),end_book=column.inventory(q,s,m,p).tolist(),maxres=res.tolist(),J_relative=float(res[3]/jscale),source_local_res= sources.tolist(),gross_exchange=gross.tolist(),internal_heat_J=hled.tolist(),events=ev.result(),history=history,cpu_wall=time.perf_counter()-start)

def case(dt,*,level=0,seconds=1200,p=P,**kw):
 m=column.cold.Mesh(level);q,s,near=initial(m,p);a,b,r=run(q,s,m,p,seconds,dt,**kw);r.update(cells=m.n,near_cells=near.tolist(),dt=dt,seconds=seconds,controls=kw)
 assert max(np.array(r['maxres'][:3])/np.maximum(1,np.abs(r['start_book'][:3])))<3e-11 and r['J_relative']<3e-11 and r['events']['max_phase_conserved']==0 and r['events']['face_relative']<1e-12 and r['events']['Jface_relative']<1e-12
 return a,b,r

def delta(a,b,aa,bb,p):
 return dict(T=float(np.max(abs(column.temperatures(a,p)-column.temperatures(aa,p)))),Ts=float(np.max(abs(column.surface_decode(b,p,Cs,Cd)[0]-column.surface_decode(bb,p,Cs,Cd)[0]))),W=float(np.max(abs(a[:,5]-aa[:,5]))),V=float(np.max(abs(a[:,6]-aa[:,6]))),L=float(np.max(abs(a[:,7]-aa[:,7]))),F=float(np.max(abs(b[:,0]-bb[:,0]))))

def dump(out):
 (HERE/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda v:v.tolist() if isinstance(v,np.ndarray) else float(v))+'\n')
if __name__=='__main__':
 sys.path.insert(0,str(corepath.parent));core=load('q49_coupled_core',corepath)
 out=dict(core_sha256=hashlib.sha256(corepath.read_bytes()).hexdigest(),sphere_thermo_sha256=hashlib.sha256(corepath.with_name('thermo.py').read_bytes()).hexdigest(),source_sha256=hashlib.sha256((ROOT/'Q-45/warm-column/model.py').read_bytes()).hexdigest(),thermo_sha256=hashlib.sha256((ROOT/'Q-45/thermo/thermo.py').read_bytes()).hexdigest())
 for dt in (120,60,30):
  a,b,r=case(dt);out[str(dt)]=r
  if dt!=120:r['refinement_delta']=delta(a,b,prev,ps,P)
  if dt==60:f,fs=a,b
  prev,ps=a,b;print(dt,r['final'],{k:v for k,v in r['events']['counts'].items() if v},flush=True);dump(out)
 for label,kw in [('no_transport',dict(transport=False)),('no_water_exchange',dict(water=False)),('no_internal_heat',dict(internal_heat=False)),('closed_horizontal',dict(water=False,internal_heat=False))]:
  aa,bb,r=case(60,**kw);r['delta_from_baseline']=delta(f,fs,aa,bb,P);out[label]=r;print(label,r['delta_from_baseline'],{k:v for k,v in r['events']['counts'].items() if v},flush=True);dump(out)
 # Exactly verify local Q45 run when added internal heat is switched off.
 m=column.cold.Mesh(0);q,s,_=initial(m,P);a,b,_=run(q,s,m,P,240,120,transport=False,internal_heat=False);aa,bb,r=column.run(q,s,m,P,240,120,radiate=False)
 out['Q45_source_equivalence']=[float(np.max(abs(a-aa))),float(np.max(abs(b-bb)))];assert max(out['Q45_source_equivalence'])<1e-7
 a,b,out['gauge_base']=case(120,seconds=240);pp=column.replace(P,href=8e5);aa,bb,out['gauge_shift']=case(120,seconds=240,p=pp);out['gauge_delta']=dict(T=float(np.max(abs(column.temperatures(a,P)-column.temperatures(aa,pp)))),Ts=float(np.max(abs(column.surface_decode(b,P,Cs,Cd)[0]-column.surface_decode(bb,pp,Cs,Cd)[0]))),material_and_momentum=float(np.max(abs(a[:,[0,1,2,3,5,6,7]]-aa[:,[0,1,2,3,5,6,7]]))))
 print('gauge',out['gauge_delta'],flush=True);dump(out)
 _,_,out['grid80']=case(120,level=1,seconds=600);print('grid80',out['grid80']['final'],{k:v for k,v in out['grid80']['events']['counts'].items() if v},flush=True);dump(out)
