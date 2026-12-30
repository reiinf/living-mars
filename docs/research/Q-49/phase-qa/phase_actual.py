"""Actual Q49 phase solver versus independent vector equilibrium oracle."""
import numpy as np,json,hashlib
from dataclasses import replace
from oracle import *
f=ROOT/'Q-49'/'sphere'/'core.py';fa=f.with_name('thermo.py')
source=hashlib.sha256(f.read_bytes()).hexdigest();adapter=hashlib.sha256(fa.read_bytes()).hexdigest()
sp=module('q49_direct_phase_qa',f);p=sp.Parameters(Tmin=155.,Tmax=310.);rng=np.random.default_rng(49111);N=1000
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
r=sp.phase(q,p);Tsp=sp.quantities(r,p)[2]
def parts(q):return np.column_stack((q[:,6],(q[:,5]-q[:,6])-q[:,7],q[:,7]))
pa=parts(r);ex=np.column_stack((V,I,L));erc=np.max(abs(pa-ex)/np.maximum(1,w[:,None]))
# Arbitrary raw phase partitions, same conserved H/W, may not have stable raw T.
# The equilibrium result must depend only on conserved state, not the raw partition.
raw=q.copy();raw[:,6]=w*rng.uniform(0.,1.,N);raw[:,7]=(w-raw[:,6])*rng.uniform(0.,1.,N);raw[::3,6]=0.;raw[::3,7]=0.;raw[1::3,6]=w[1::3];raw[1::3,7]=0.
r2=sp.phase(raw,p)
pg=replace(p,href=2312345.67);qg=q.copy();qg[:,4]+=pg.href*w;rg=sp.phase(qg,pg);Tg=sp.quantities(rg,pg)[2]
# Need tolerate tiny reference shifts at exact boundaries, not fake species.
res=dict(core_sha=source,thermo_sha=adapter,constructed=N,exact_dry=int((w==0).sum()),triple_mixed=int(((T==th.TM)&(i>0)&(l>0)).sum()),
  max_oracle_T_K=float(np.max(abs(TT-Tsp))),max_oracle_phase_kg_m2=float(np.max(abs(pa-ex))),max_oracle_phase_relative=float(erc),
  max_equilibrium_energy_relative=float(np.max(abs(hmix(TT,s,w,V,I,L,p)-conserved(q)[2])/np.maximum(1,abs(conserved(q)[2])))),
  exact_conserved=bool(np.array_equal(q[:,:6],r[:,:6]) and np.array_equal(raw[:,:6],r2[:,:6])),
  arbitrary_partition_invariance=bool(np.array_equal(r,r2)),max_reference_gauge_T_K=float(np.max(abs(Tg-Tsp))),
  max_reference_gauge_phase_kg_m2=float(np.max(abs(parts(rg)-pa))),max_reference_gauge_phase_relative=float(np.max(abs(parts(rg)-pa)/np.maximum(1,w[:,None]))),
  min_represented_species=float(pa.min()))
# Domain rejects, explicit negative physical phase, impossible H.
checks=[]
for name,modify in [
 ('negative vapour',lambda a:a.__setitem__((0,6),-1.)),
 ('negative liquid',lambda a:a.__setitem__((0,7),-1.)),
 ('negative represented ice',lambda a:a.__setitem__((0,7),a[0,5]-a[0,6]+1e-6)),
 ('no dry',lambda a:a.__setitem__((0,0),a[0,5])),
 ('outside thermal bracket',lambda a:a.__setitem__((0,4),-1e9)),
 ]:
    a=q.copy();modify(a)
    try:sp.phase(a,p);checks.append([name,False])
    except ValueError:checks.append([name,True])
res['guards']=checks
assert all(z[1] for z in checks) and res['exact_conserved'] and res['arbitrary_partition_invariance']
assert source==hashlib.sha256(f.read_bytes()).hexdigest() and adapter==hashlib.sha256(fa.read_bytes()).hexdigest()
print(json.dumps(res,indent=2))
