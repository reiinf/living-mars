"""Reproduce the two near limiter-tie gauge differences with actual current core."""
from pathlib import Path
import importlib.util,sys,json,hashlib
from dataclasses import replace
import numpy as np
ROOT=Path(__file__).resolve().parents[2];f=ROOT/'Q-43'/'active'/'core.py'
sp=importlib.util.spec_from_file_location('q43_entropy_gauge_diag',f);core=importlib.util.module_from_spec(sp);sys.modules[sp.name]=core;sp.loader.exec_module(core)
p=core.Parameters();rng=np.random.default_rng(2026123043);records=[]
for case in range(12):
    m=core.Mesh(1 if case<9 else 2);x=m.xyz[:,0];s=170*(1+rng.uniform(-.05,.05,m.n));w=rng.uniform(0,.15,m.n);v=w*rng.uniform(0,1,m.n)
    if case%3==0:w[x>.15]=0;v[x>.15]=0
    if case%4==0:v[x<-.2]=0
    if case%5==0:v[x>.2]=w[x>.2]
    T=rng.uniform(185,224,m.n);u=rng.normal(0,12,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
    if case not in (0,4,10): continue
    q=core.state(s,T,w,v,m,p,u);active=bool(case%2)
    pg=replace(p,href=2312345.67);qg=q.copy();qg[:,4]+=pg.href*qg[:,5]
    def comp(a,b):
        aa=a.copy();bb=b.copy();bb[:,4]-=pg.href*bb[:,5];ds=abs(aa-bb)
        err=ds/np.maximum(1,abs(aa));idx=np.unravel_index(err.argmax(),err.shape)
        Ta=core.quantities(a,p)[2];Tb=core.quantities(b,pg)[2]
        return dict(normalized=float(err[idx]),which=[int(x) for x in idx],max_T_K=float(np.max(abs(Ta-Tb))),max_wind_m_s=float(np.max(np.linalg.norm(a[:,1:4]/a[:,0,None]-b[:,1:4]/b[:,0,None],axis=1))),
        max_water_kg_m2=float(ds[:,5].max()),max_vapour_kg_m2=float(ds[:,6].max()),values=[float(aa[idx]),float(bb[idx])])
    a=[];b=[];r,info=core.run(q,m,p,400,active=active,high=True,dtmax=100,on_flux=lambda **x:a.append({k:x[k].copy() for k in ('old','stage1_raw','stage1','stage2_raw','final')}))
    rg,ig=core.run(qg,m,pg,400,active=active,high=True,dtmax=100,on_flux=lambda **x:b.append({k:x[k].copy() for k in ('old','stage1_raw','stage1','stage2_raw','final')}))
    records.append(dict(case=case,initial=comp(q,qg),steps=[{k:comp(a[i][k],b[i][k]) for k in a[i]} for i in range(len(a))],final=comp(r,rg)))
print(json.dumps(dict(source_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),records=records),indent=2))
