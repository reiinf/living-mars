"""Actual Q49 common-flux low-order reference gauge heldouts."""
import numpy as np,json,hashlib
from dataclasses import replace
from oracle import *
f=ROOT/'Q-49'/'sphere'/'core.py';fa=f.with_name('thermo.py')
source=hashlib.sha256(f.read_bytes()).hexdigest();adapter=hashlib.sha256(fa.read_bytes()).hexdigest()
sp=module('q49_gauge_qa',f);p=sp.Parameters(Tmin=155.,Tmax=310.);pg=replace(p,href=2312345.67)
rows=[]
for lev,case in [(1,'mixed_family'),(2,'mixed_family'),(2,'warm_mixed_zero_liquid'),(2,'empty_local_vapour'),(1,'triple')]:
 m=sp.Mesh(lev);x=m.xyz[:,0];y=m.xyz[:,1]
 if case=='warm_mixed_zero_liquid':
    s=2200*(1+.003*x);T=285+.15*y;w=s*(.10+.01*x)
 elif case=='triple':
    s=2200*(1+.003*x);T=np.full(m.n,th.TM);w=s*.14
 else:
    s=2000*(1+.005*x);T=np.where(x<0,265.,285.)+.1*y;w=s*.12
 if case=='empty_local_vapour':w[y<0]=0
 v=np.empty_like(s);l=np.zeros_like(s)
 for k,mk in [('ice',T<=th.TM),('liquid',T>th.TM)]:
    v[mk]=th.sat_v(T[mk],s[mk],w[mk],p,k)
    if k=='liquid':l[mk]=w[mk]-v[mk]
 if case=='warm_mixed_zero_liquid':v[x>0]=w[x>0];l=w-v
 if case=='triple':l=(w-v)*(.5+.4*x)
 u=12*np.cross([0.,0.,1.],m.xyz)
 q=sp.state(s,T,w,v,l,m,p,u);qg=q.copy();qg[:,4]+=pg.href*w
 info=dict(n=m.n,case=case)
 try:
    a,st=sp.run(q,m,p,600.,dtmax=100.);b,sg=sp.run(qg,m,pg,600.,dtmax=100.)
    Ta=sp.quantities(a,p)[2];Tb=sp.quantities(b,pg)[2];ua=a[:,1:4]/a[:,0,None];ub=b[:,1:4]/b[:,0,None]
    b0=b.copy();b0[:,4]-=pg.href*b0[:,5];D=abs(a-b0);norm=D/np.maximum(1,abs(a));ix=np.unravel_index(norm.argmax(),a.shape)
    info.update(status='pass',steps=[st['steps'],sg['steps']],retries=[st['retries'],sg['retries']],max_component_relative=float(norm[ix]),argmax=list(map(int,ix)),
     max_T_K=float(np.max(abs(Ta-Tb))),max_wind_m_s=float(np.max(np.linalg.norm(ua-ub,axis=1))),max_water_kg_m2=float(D[:,5].max()),
     max_vapour_kg_m2=float(D[:,6].max()),max_liquid_kg_m2=float(D[:,7].max()),max_density_kg_m2=float(D[:,0].max()),max_energy_J_m2=float(D[:,4].max()))
 except (ValueError,RuntimeError) as e:info.update(status='fail closed',reason=str(e))
 rows.append(info)
assert source==hashlib.sha256(f.read_bytes()).hexdigest() and adapter==hashlib.sha256(fa.read_bytes()).hexdigest()
print(json.dumps(dict(core_sha=source,thermo_sha=adapter,records=rows),indent=2))
