"""Actual Q49 phase solver versus independent vector equilibrium oracle."""
import numpy as np,json,hashlib
from dataclasses import replace
from oracle import *
f=ROOT/'Q-49'/'sphere'/'core.py';fa=f.with_name('thermo.py')
source=hashlib.sha256(f.read_bytes()).hexdigest();adapter=hashlib.sha256(fa.read_bytes()).hexdigest()
old=fa.with_name('thermo-pre-inverse.py');sp=module('q49_previous_inverse_qa',old);p=sp.Parameters(Tmin=155.,Tmax=310.);rng=np.random.default_rng(49111);N=1000
s=10**rng.uniform(1,4.2,N);w=s*rng.uniform(0.,.5,N);w[::13]=0.;w[1::19]=1e-20
T=rng.uniform(155,310,N);T[::4]=th.TM;T[2::23]=155.;T[3::23]=310.
v=np.empty(N);i=np.zeros(N);l=np.zeros(N)
for kind,m in [('ice',T<=th.TM),('liquid',T>th.TM)]:
 v[m]=th.sat_v(T[m],s[m],w[m],p,kind)
 if kind=='ice':i[m]=w[m]-v[m]
 else:l[m]=w[m]-v[m]
m=T==th.TM;frac=rng.uniform(0.,1.,N);l[m]=(w[m]-v[m])*frac[m];i[m]=(w[m]-v[m])-l[m]
u=rng.normal(0,30,(N,3));H=hmix(T,s,w,v,i,l,p);E=np.asarray(H+np.asarray(s,LD)*np.sum(np.asarray(u,LD)**2,axis=1)/2,float)
q=np.column_stack((s,s[:,None]*u,E,w,v,l));TT,V,I,L=phase_from_q(q,p)
r=sp.phase(q,p);rows=[]
for j in range(len(r)):
 try:sp.quantities(r[j:j+1],p)
 except Exception as e:
  rows.append(dict(index=j,initial_T=float(T[j]),oracle_T=float(TT[j]),sigma=float(s[j]),water=float(w[j]),oracle_v=float(V[j]),oracle_i=float(I[j]),oracle_l=float(L[j]),actual_q=r[j].tolist(),reason=str(e)))
print(json.dumps(dict(previous_thermo_sha=hashlib.sha256(old.read_bytes()).hexdigest(),failures=rows),indent=2))
