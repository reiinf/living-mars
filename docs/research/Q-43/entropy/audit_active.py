"""Independent actual Q43 active high-order constituent audit, source SHA archived."""
from pathlib import Path
import importlib.util,sys,json,hashlib
from dataclasses import replace
import numpy as np
from oracle import *
ROOT=Path(__file__).resolve().parents[2]
f=ROOT/'Q-43'/'active'/'core.py'
sp=importlib.util.spec_from_file_location('q43_entropy_heldout',f);core=importlib.util.module_from_spec(sp);sys.modules[sp.name]=core;sp.loader.exec_module(core)
p=core.Parameters();rng=np.random.default_rng(2026123043);records=[]
def independentJ(q,m,p):
    return m.radius*np.sum(np.cross(np.array([0.,0.,1.]),m.xyz)*q[:,1:4],axis=1)+p.rotation*m.radius**2*(1-m.xyz[:,2]**2)*q[:,0]
def criterion(a,b,expected):
    return float(np.max(np.abs(b-a-expected))/max(1.,np.max(np.abs(a)),np.max(np.abs(b)),np.max(np.abs(expected))))
def make_callback(stats,p,m):
    def callback(**kw):
        q,x,y,z=kw['old'],kw['stage1_raw'],kw['stage1'],kw['stage2_raw'];dt=kw['dt']
        # Actual accepted stages independent explicit edge scatter.
        for aa,bb,F,heat,source in [(q,x,kw['flux1'],kw['heat1'],kw['j_source1']),(y,z,kw['flux2'],kw['heat2'],kw['j_source2'])]:
            scat=np.zeros((m.n,7))
            np.add.at(scat,m.l,-F);np.add.at(scat,m.r,F);scat*=dt/m.area[:,None]
            scat[:,1]+=dt*heat;scat[:,4]+=dt*source
            def col(q):return np.column_stack((q[:,0],q[:,4],q[:,5],q[:,6],independentJ(q,m,p),q[:,0]-q[:,5],q[:,5]-q[:,6]))
            a,b=col(aa),col(bb)
            for k in range(7):stats['stage_error']=max(stats['stage_error'],criterion(a[:,k],b[:,k],scat[:,k]))
            stats['min_species']=min(stats['min_species'],float(np.min(b[:,[0,2,3,5,6]])))
            stats['min_transport_S']=min(stats['min_transport_S'],weighted_delta(aa,bb,m,p))
            stats['stages']+=1
        stats['min_phase_pressure_S']=min(stats['min_phase_pressure_S'],weighted_delta(x,y,m,p,entropy_pressure))
    return callback
for case in range(12):
    m=core.Mesh(1 if case<9 else 2);x=m.xyz[:,0];s=170*(1+rng.uniform(-.05,.05,m.n));w=rng.uniform(0,.15,m.n);v=w*rng.uniform(0,1,m.n)
    if case%3==0:
        w[x>.15]=0;v[x>.15]=0
    if case%4==0:v[x<-.2]=0
    if case%5==0:v[x>.2]=w[x>.2]
    T=rng.uniform(185,224,m.n);u=rng.normal(0,12,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
    q=core.state(s,T,w,v,m,p,u);active=bool(case%2)
    stats=dict(case=case,active=active,stage_error=0.,min_species=1e9,min_transport_S=1e9,min_phase_pressure_S=1e9,stages=0)
    try:
        r,info=core.run(q,m,p,400,active=active,high=True,dtmax=100,on_flux=make_callback(stats,p,m))
        stats.update(status='pass',counter_entropy_area=weighted_delta(q,r,m,p),ledger={k:info[k] for k in ('total_relative','water_relative','energy_relative_residual','axial_characteristic_relative_residual','retries')})
        # Water energy reference covariance, independent heldout gauge.
        pg=replace(p,href=2312345.67);qg=q.copy();qg[:,4]+=pg.href*qg[:,5]
        rg,ig=core.run(qg,m,pg,400,active=active,high=True,dtmax=100)
        rg[:,4]-=pg.href*rg[:,5]
        stats['gauge_max_relative']=float(np.max(abs(r-rg)/np.maximum(1.,abs(r))))
    except Exception as e:stats.update(status='failure',reason=f'{type(e).__name__}: {e}')
    records.append(stats)
# Constant-composition all-vapour Q41 counter (same physical input, high reconstruction).
for cap in (float('inf'),30.):
    m=core.Mesh(3);fw=.0002;re=p.R*(1-fw)+p.Rv*fw;ce=p.cp*(1-fw)+p.cpv*fw
    pp=core.balanced.Parameters(R=re,cp=ce,g=p.g,rotation=p.rotation,drag=0.)
    bb=core.balanced.equilibrium(m,pp,20,210);s,u,T,_=core.balanced.vars(bb,pp)
    s=s*(1+.01*m.xyz[:,0]);q=core.state(s,T,s*fw,s*fw,m,p,u)
    r,info=core.run(q,m,p,3600,dtmax=cap,high=True)
    records.append(dict(kind='all_vapour_counter',dt_cap=None if np.isinf(cap) else cap,entropy_area_delta_J_kgK=weighted_delta(q,r,m,p),entropy_pressure_delta_J_kgK=weighted_delta(q,r,m,p,entropy_pressure),phase_zero=bool(np.array_equal(r[:,5],r[:,6])),ledger=info))
# Dry and constant-composition active high relative to actual Q41 baseline.
fb=ROOT/'Q-41'/'moist-core'/'coupled.py';sb=importlib.util.spec_from_file_location('q41_entropy_compare_actual',fb);old=importlib.util.module_from_spec(sb);sys.modules[sb.name]=old;sb.loader.exec_module(old)
for level in (1,2):
    m=core.Mesh(level);s=170*(1+.013*m.xyz[:,0]);T=223+.12*m.xyz[:,1]
    u=12*np.cross([0.,0.,1.],m.xyz)+1.2*(np.array([1.,0.,0.])-m.xyz[:,0,None]*m.xyz)
    for fw in (0.,.00005):
        q=core.state(s,T,s*fw,s*fw,m,p,u);r,info=core.run(q,m,p,800,active=True,high=True,dtmax=100)
        rr,ii=old.run(q,m,p,800,active=True,dtmax=100)
        records.append(dict(kind='dry_constant_composition',level=level,fw=fw,state_relative=float(np.max(abs(r-rr)/np.maximum(1,abs(rr)))),phase_zero=bool(np.array_equal(r[:,5],r[:,6])),steps=[info['steps'],ii['steps']]))
print(json.dumps(dict(source_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),records=records),indent=2))
