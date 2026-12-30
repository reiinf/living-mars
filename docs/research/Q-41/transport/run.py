"""Actual Q39 dry callbacks. One dry integration feeds all chosen transports."""
from pathlib import Path
import numpy as np,json,sys,time,math,hashlib,importlib.util,argparse,os
from scipy.special import erf,erfi
from fct import Geometry,Ledger
CORE=Path(__file__).resolve().parents[2]/'Q-39'/'core'/'balanced.py'
def load(path):
 sp=importlib.util.spec_from_file_location('q41_q39_core',path);api=importlib.util.module_from_spec(sp);sys.modules[sp.name]=api;sp.loader.exec_module(api);return api
R=3389500.;SOL=88775.;T=210.
def init(api,m,p,U):
 A=(.5*U*U+p.rotation*R*U)/(p.R*T);z=m.xyz[:,2]
 norm=np.sqrt(np.pi)*erf(np.sqrt(A))/(2*np.sqrt(A)) if A>1.e-12 else np.sqrt(np.pi)*erfi(np.sqrt(-A))/(2*np.sqrt(-A)) if A < -1e-12 else 1.
 s=636/p.g*np.exp(-A*z*z)/norm
 return api.state(s,T,m,p,U*np.cross([0,0,1.],m.xyz))
def pair(c):return np.vstack((c,1-c))
def analytic(m,U,days,case):
 x,y,z=m.xyz.T;theta=U/R*days*SOL
 if case=='lat':return .001+.0009*np.sin(4*z)
 if case=='smooth':return .1+.08*(np.cos(theta)*x+np.sin(theta)*y)
 if case=='front':return (.0002+.0016*(np.cos(theta+.23)*x+np.sin(theta+.23)*y>0)).astype(float)
 if case=='zero_front':return (np.cos(theta+.23)*x+np.sin(theta+.23)*y>0).astype(float)
 if case=='uniform':return np.full(m.n,.25)
 if case=='multi_zero':
  h=(np.cos(theta+.23)*x+np.sin(theta+.23)*y>0).astype(float)
  return np.stack((.001*h,.001*(1-h),np.full(m.n,.999)))
 if case=='multi':
  xrot=np.cos(theta)*x+np.sin(theta)*y
  v=.0007*(1+.8*xrot);i=.0004*(1-.9*xrot)
  return np.stack((v,i,1-v-i))
 raise ValueError(case)
def ratios(m,U,case):
 x=analytic(m,U,0.,case);return x if case in ('multi','multi_zero') else pair(x)
def report(m,ledger,U,days,case):
 c=ledger.X/ledger.mass;ideal=analytic(m,U,days,case);w=ledger.mass; norm=lambda x:float(w@x/w.sum())
 if case in ('multi','multi_zero'):
  errs=[norm(abs(a-b)) for a,b in zip(c,ideal)]
  water=c[0]+c[1];ref=ideal[0]+ideal[1]
  return dict(L1_component=errs,total_water_L1=norm(abs(water-ref)),total_water_inventory_error=float(abs(ledger.X[:2].sum()-ledger.initial[:2].sum())/ledger.initial[:2].sum()),**ledger.summary())
 x=c[0];initial=ledger.initial_ratios[0];mean=ledger.initial[0]/ledger.mass.sum()
 v0=norm((initial-mean)**2);vf=norm((x-mean)**2)
 return dict(L1=norm(abs(x-ideal)),L2=math.sqrt(norm((x-ideal)**2)),max_error=float(np.max(abs(x-ideal))),
     min_ratio=float(x.min()),max_ratio=float(x.max()),variance_ratio=vf/v0 if v0>1e-24 else None,**ledger.summary())
def bench(api,l,days,U,methods,cases,out,checkpoint=None):
 m=api.Mesh(l,R);p=api.Parameters();z=np.zeros(m.n);q=init(api,m,p,U);q0=q.copy()
 geo=Geometry(m);L={(method,case):Ledger(m,q[:,0],ratios(m,U,case),method,geo) for method in methods for case in cases}
 cpu={k:0. for k in L};t0=time.process_time();steps=0;sha=hashlib.sha256(CORE.read_bytes()).hexdigest()
 def cb(**kw):
  for k,o in L.items():
   t=time.process_time();o.callback(**kw);cpu[k]+=time.process_time()-t
 for day in range(1,days+1):
  q,info=api.run(q,z,m,p,SOL,on_step=cb);steps+=info['steps']
  s,u,tt,_=api.vars(q,p);s0,u0,_,_=api.vars(q0,p)
  reports={method:{case:dict(report(m,L[method,case],U,day,case),callback_cpu_s=cpu[method,case]) for case in cases} for method in methods}
  result=dict(cells=m.n,sols=day,U=U,steps=steps,cpu_s=time.process_time()-t0,core_sha256=sha,wind_RMS=float(np.sqrt(m.area@np.sum((u-u0)**2,axis=1)/m.area.sum())),dry_mass_relative=float(m.area@(s-s0)/(m.area@s0)),last_info=info,transport=reports)
  line=json.dumps(result,allow_nan=False)
  if out:
   with open(out,'a') as f:f.write(line+'\n');f.flush();os.fsync(f.fileno())
  else:print(line,flush=True)
  if checkpoint:
   cp=Path(checkpoint);tmp=cp.with_name(cp.name+'.tmp.npz')
   np.savez(tmp,q=q,meta=json.dumps(dict(day=day,U=U,methods=methods,cases=cases,core_sha256=sha)),**{method+'_'+case:o.X for (method,case),o in L.items()});os.replace(tmp,cp)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('level',type=int);p.add_argument('sols',type=int);p.add_argument('--U',type=float,default=20.);p.add_argument('--methods',default='donor,fct,center');p.add_argument('--cases',default='lat,smooth,front,uniform,multi');p.add_argument('--out');p.add_argument('--checkpoint');a=p.parse_args()
 if a.out and Path(a.out).exists():raise ValueError('refuse overwrite existing results; choose fresh output path')
 bench(load(CORE),a.level,a.sols,a.U,a.methods.split(','),a.cases.split(','),a.out,a.checkpoint)
