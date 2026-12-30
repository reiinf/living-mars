"""Finite seeded smooth perturbations, independent entropy gradient oracle."""
from harness import *
p0=Path(__file__).resolve().parents[1]/'core'/'balanced.py';api=module(p0,'entropy_stress_core')
def entropy_rate(q,m,p,rhs):
 s,u,t,_=api.vars(q,p)
 grad=np.column_stack((p.cp*np.log(t)-p.R*np.log(s)-p.R-p.cp+.5*np.sum(u*u,axis=1)/t,-u/t[:,None],1/t))
 return float(np.sum(m.area[:,None]*grad*rhs)/(m.area@s))
def states(m,p,seed=60239):
 q,z=initial(api,m,p,'steady');s,u,t,_=api.vars(q,p,z);x,y,zunit=m.xyz.T
 H=np.column_stack((x,y,zunit,x*y,x*zunit,y*zunit,x*x-y*y))
 rng=np.random.default_rng(seed)
 # Axis-aligned independent pressure stress; x is the known reported counterexample.
 for i,h in enumerate((x,y,zunit,.7*x+.3*x*zunit)):
  yield -4+i,'pure_pressure',api.state(s*(1+.01*h),t,m,p,u)
 for i in range(24):
  C=rng.normal(size=7);C/=np.max(np.abs(H@C))
  h=H@C
  if i%3==0:
   yield i,'pressure',api.state(s*(1+.01*h),t,m,p,u)
  elif i%3==1:
   yield i,'thermal',api.state(s,t*(1+.01*h),m,p,u)
  else:
   v=rng.normal(size=3);v-=0 # tangential projection below
   v=v-np.sum(v*m.xyz,axis=1)[:,None]*m.xyz
   v/=np.max(np.linalg.norm(v,axis=1))
   yield i,'velocity',api.state(s,t,m,p,u+.2*h[:,None]*v)
for l in (2,3):
 m=api.Mesh(l,R);p=api.Parameters();z=np.zeros(m.n);rec=api.Reconstruction(m,True)
 rows=[];qs=[]
 for i,kind,q in states(m,p):
  rhs,*_=rec.calc(q,z,p)
  rate=entropy_rate(q,m,p,rhs);rows.append(dict(i=i,kind=kind,entropy_rate_J_per_kgK_s=rate));qs.append(q)
 # Also run worst negative or smallest derivative, independent of author tests.
 worst=min(range(len(rows)),key=lambda i:rows[i]['entropy_rate_J_per_kgK_s'])
 runs=[]
 for idx in dict.fromkeys((worst,0,1,2,3)):
  q=qs[idx];b=pools(m,p,q,z,api)
  for beta in (0.,.1,.5) if idx in (worst,0) else (0.,):
   # fixed exploratory values, not parameter optimization
   audit=Audit(m,q);r,info=api.run(q,z,m,p,3600,on_flux=audit,on_jflux=audit.jflux,entropy_viscosity=beta)
   a=pools(m,p,r,z,api);ss,uu,tt,_=api.vars(r,p,z)
   runs.append(dict(case_id=rows[idx]['i'],beta=beta,entropy_delta_J_per_kgK=(a['entropy']-b['entropy'])/b['mass'],A_delta_J=a['available']-b['available'],A_delta_over_E0=(a['available']-b['available'])/b['energy'],M_relative=(a['mass']-b['mass'])/b['mass'],E_relative=(a['energy']-b['energy'])/b['energy'],J_relative=(a['absJ']-b['absJ'])/b['absJ'],wind_response_RMS=norms(m,np.linalg.norm(uu-api.vars(q,p,z)[1],axis=1)),Tmin=float(tt.min()),max_stage_errors=audit.summary(),info=info))
 print(json.dumps(dict(cells=m.n,seed=60239,perturbations=rows,worst_case=rows[worst],runs=runs)),flush=True)
