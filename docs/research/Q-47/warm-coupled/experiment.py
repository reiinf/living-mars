"""Matched coupled tests using actual Q45 finite warm source and Q47 warm sphere.
No fixed forcing of water, no real precipitation or geographical assignment.
"""
from pathlib import Path
import sys, importlib.util, numpy as np, json, hashlib, time
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
column=load('q47_warm_source',ROOT/'Q-45/warm-column/model.py')
P=column.backend().Parameters(Tmin=155,Tmax=310)
corepath=HERE.parent/'sphere/core.py'
core=None
Cs=4e4;Cd=2e5

def initialize(kind,m,p):
 x,y,z=m.xyz.T;dryP=16000+250*x;d=dryP/p.g
 if kind=='trace':
  T=285+1.5*y;w=.06+.025*x;v=w.copy();l=np.zeros(m.n);F=2+.25*z;Ts=285+1.5*x
 elif kind=='liquid':
  T=284+1.25*y;w=260+35*x;v=np.array([column.sat_v(t,dd+ww,ww,p,'liquid') for t,dd,ww in zip(T,d,w)]);l=w-v;F=1.5+.25*z;Ts=284+1.25*x
  assert np.min(l)>0
 else:raise ValueError('unknown scenario')
 q=column.state(d+w,T,w,v,l,m,p);q,T=column.phase(q,p);s=column.surface_state(F,Ts,np.full(m.n,282.),m,p,Cs,Cd)
 return q,s

def diagnostics(q,s,m,p):
 A=m.area/m.area.sum();T,Ts,Td,Lf=column.check(q,s,m,p,Cs,Cd);v=q[:,6];l=q[:,7];i=q[:,5]-v-l;u=q[:,1:4]/q[:,0,None]
 spread=lambda a:[float(np.min(a)),float(np.max(a))]
 variance=lambda a:float(A@((a-A@a)**2))
 return dict(T=spread(T),Ts=spread(Ts),wind=spread(np.linalg.norm(u,axis=1)),dryPressure=spread((q[:,0]-q[:,5])*p.g),totalPressure=spread(q[:,0]*p.g),airWater=float(A@q[:,5]),airVapour=float(A@v),airLiquid=float(A@l),airIce=float(A@i),groundWater=float(A@s[:,0]),groundLiquid=float(A@Lf),groundIce=float(A@(s[:,0]-Lf)),W_variance=variance(q[:,5]),pressureVariance=variance(q[:,0]*p.g))

class Horizontal:
 """Capture boundary conservation for every real horizontal half-step.
 Does not alter returned state; source/flux run remains actual Q47 engine."""
 def __init__(self,high):self.high=high;self.count=0;self.res=np.zeros(4);self.hs=0;self.phase_before_after=0.;self.samples=[];self.max_sat=0.;self.max_sup=0.
 def __call__(self,q,m,p,seconds):
  a=m.area/m.area.sum();before=np.array([a@(q[:,0]-q[:,5]),a@q[:,5],a@q[:,4],a@column.cold.horiz.j_density(q[:,:7],m,p)]);v=q[:,6].copy()
  r,log=core.run(q,m,p,seconds,kind='liquid',high=self.high)
  after=np.array([a@(r[:,0]-r[:,5]),a@r[:,5],a@r[:,4],a@column.cold.horiz.j_density(r[:,:7],m,p)]);self.res=np.maximum(self.res,abs(after-before));self.count+=1;self.hs+=log['steps'];self.phase_before_after+=abs(float(a@(r[:,6]-v)))
  T=column.temperatures(r,p);vp=column.vapour_pressure(r,p);es=np.array([column.psat(t) for t in T]);cloud=r[:,7]>1e-10
  self.max_sup=max(self.max_sup,float(np.max(np.maximum(0,(vp-es)/es))))
  if np.any(cloud):self.max_sat=max(self.max_sat,float(np.max(abs(vp[cloud]/es[cloud]-1))))
  assert self.max_sat<1e-8 and self.max_sup<1e-8
  if len(self.samples)<2:self.samples.append(log)
  return r,log
 def stats(self):return dict(calls=self.count,steps=self.hs,maxres=self.res.tolist(),abs_mean_vapour_change_sum=float(self.phase_before_after),max_cloud_saturation=self.max_sat,max_supersaturation=self.max_sup,first_logs=self.samples)

def case(kind,dt,*,level=0,seconds=1200,horizontal=True,source=True,high=False,p=P):
 m=column.cold.Mesh(level);q,s=initialize(kind,m,p);initial=diagnostics(q,s,m,p);solver=Horizontal(high) if horizontal else None
 # For water-rich atmosphere, inherited dry optical closure is invalid.
 radiate=kind=='trace';k=3e-7 if source else 0.;settle=1e-5 if source else 0.
 tic=time.perf_counter();a,b,info=column.run(q,s,m,p,seconds,dt,Cs=Cs,Cd=Cd,k=k,settle=settle,radiate=radiate,horizontal=solver)
 t=time.perf_counter()-tic;info.update(initial=initial,final_fields=diagnostics(a,b,m,p),horizontal_checks=solver.stats() if solver else None,mode=dict(kind=kind,high=high,transport=horizontal,source=source,radiate=radiate,dt=dt,seconds=seconds,cells=m.n),cpu_wall=t)
 assert max(np.array(info['maxres'][:3])/np.maximum(1,np.abs(info['start'][:3])))<3e-11 and info['J_relative']<3e-11
 return a,b,info

def field_delta(a,b,aa,bb,p):
 T1=column.temperatures(a,p);T2=column.temperatures(aa,p);S1=column.surface_decode(b,p,Cs,Cd)[0];S2=column.surface_decode(bb,p,Cs,Cd)[0]
 return dict(T=float(np.max(abs(T1-T2))),Ts=float(np.max(abs(S1-S2))),W=float(np.max(abs(a[:,5]-aa[:,5]))),V=float(np.max(abs(a[:,6]-aa[:,6]))),L=float(np.max(abs(a[:,7]-aa[:,7]))),F=float(np.max(abs(b[:,0]-bb[:,0]))),wind=float(np.max(np.linalg.norm(a[:,1:4]/a[:,0,None]-aa[:,1:4]/aa[:,0,None],axis=1))))

def dump(out):
 (HERE/'results.json').write_text(json.dumps(out,indent=2,default=lambda v:v.tolist() if isinstance(v,np.ndarray) else float(v),allow_nan=False)+'\n')
if __name__=='__main__':
 sys.path.insert(0,str(corepath.parent));core=load('q47_actual_warm_sphere',corepath);out=dict(source_sha256=hashlib.sha256((ROOT/'Q-45/warm-column/model.py').read_bytes()).hexdigest(),thermo_sha256=hashlib.sha256((ROOT/'Q-45/thermo/thermo.py').read_bytes()).hexdigest(),core_sha256=hashlib.sha256(corepath.read_bytes()).hexdigest(),adapter_sha256=hashlib.sha256(corepath.with_name('thermo_adapter.py').read_bytes()).hexdigest())
 for kind in ('trace','liquid'):
  cases={};out[kind]=cases;duration=2400 if kind=='trace' else 1200
  for dt in (120,60,30):
   a,b,r=case(kind,dt,seconds=duration);cases[str(dt)]=r
   if dt!=120:r['refinement_delta']=field_delta(a,b,prev,ps,P)
   if dt==60:f,fs=a,b
   prev,ps=a,b;print(kind,dt,r['final_fields'],r['maxres'],flush=True);dump(out)
  # Matched controls on the same initial conditions with dt60; use identical fine comparison.
  for label,opt in [('no_transport',dict(horizontal=False)),('no_water_exchange',dict(source=False)),('high_order',dict(high=True))]:
   aa,bb,rr=case(kind,60,seconds=duration,**opt);rr['delta_from_baseline']=field_delta(f,fs,aa,bb,P);cases[label]=rr
   print(kind,label,rr['delta_from_baseline'],rr['maxres'],flush=True);dump(out)
 # Common water energy reference shift with actual warm liquid + horizontal source.
 a,b,out['gauge_base']=case('liquid',120,seconds=240);pp=column.replace(P,href=8e5);aa,bb,out['gauge_shift']=case('liquid',120,seconds=240,p=pp)
 out['gauge_delta']=dict(T=float(np.max(abs(column.temperatures(a,P)-column.temperatures(aa,pp)))),Ts=float(np.max(abs(column.surface_decode(b,P,Cs,Cd)[0]-column.surface_decode(bb,pp,Cs,Cd)[0]))),material_and_momentum=float(np.max(abs(a[:,[0,1,2,3,5,6,7]]-aa[:,[0,1,2,3,5,6,7]]))))
 print('gauge',out['gauge_delta'],flush=True);dump(out)
