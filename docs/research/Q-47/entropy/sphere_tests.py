"""Actual Q47 nonlinear sphere temporal guard and independent phase/gauge audit."""
import numpy as np,json,hashlib,time
from dataclasses import replace
from guard import module,ROOT,run,components,domain,global_bilinear,UnsupportedDomain,GuardExhausted,thermo
import independent
f=ROOT/'Q-47'/'sphere'/'core.py';fa=f.with_name('thermo_adapter.py')
core_sha=hashlib.sha256(f.read_bytes()).hexdigest();adapter_sha=hashlib.sha256(fa.read_bytes()).hexdigest()
sp=module('q47_sphere_guard_audit',f);p=sp.Parameters(Tmin=155.,Tmax=310.)
class Stable:
    def __init__(self,kind):self.kind=kind
    def __getattr__(self,n):
        if n in ('quantities','phase','entropy_area','entropy_pressure','bound','partial_pressure'):
            return lambda *a,**kw:getattr(sp,n)(*a,kind=self.kind,**kw)
        return getattr(sp,n)
    def Reconstruction(self,m,high=True,kind='auto'):return sp.Reconstruction(m,high,self.kind)
def cases(m,name):
    x=m.xyz[:,0];y=m.xyz[:,1]
    if name.startswith('warm'):
        k='liquid';s=2200*(1+.003*x);T=285.+.15*y;w=s*(.10+.01*x)
        v=thermo.sat_v(T,s,w,p,k)
        if name=='warm_active':v*=.99
        else:v*=.998
        if name=='warm_mixed_liquid_zero':v[x>0]=w[x>0]
        l=w-v
    elif name.startswith('dry'):
        k='ice';s=170*(1+.0005*x);T=210+.05*y;w=np.zeros(m.n);v=w.copy();l=w.copy()
    else:
        k='ice';s=170*(1+.002*x);T=210+.15*y;w=s*(.0001+.00005*x)
        if name=='cold_active':
            T=188.+.1*y;v=w.copy()
        elif name=='mixed_zero':
            v=w.copy();v[x<0]=0
        elif name=='all_ice':v=np.zeros_like(w)
        else:v=w.copy()
        l=np.zeros_like(w)
    u=12*np.cross([0.,0.,1.],m.xyz)
    q=sp.state(s,T,w,v,l,m,p,u);return q,k
def guarded(q,m,k,seconds,act,high,reduced):
    stats=dict(sampled_steps=0,max_area_G_delta_difference=0.,min_independent_area_delta=float('inf'),min_independent_phase_delta=float('inf'),
               max_temperature_inversion_K=0.,max_phase_saturation_defect=0.,max_independent_state_ledger=0.,max_independent_liquid_ledger=0.)
    A=np.asarray(m.area,dtype=np.longdouble);M=global_bilinear(A,q[:,0]);mod=Stable(k);calls=0
    def audit(**r):
        nonlocal calls
        calls+=1
        # Independently scatter all actual accepted face fluxes, including liquid,
        # without calling sphere's own accumulation. No external forcing.
        for aa,bb,F in [(r['old'],r['stage1'],r['flux1']),(r['stage1'],r['stage2'],r['flux2'])]:
            scat=np.zeros((m.n,8));np.add.at(scat,m.l,-F);np.add.at(scat,m.r,F);scat*=r['dt']/m.area[:,None]
            def cols(q):
                c=components(q)
                J=m.radius*np.sum(np.cross(np.array([0.,0.,1.]),m.xyz)*q[:,1:4],axis=1)+p.rotation*m.radius**2*(1-m.xyz[:,2]**2)*q[:,0]
                return np.column_stack((q[:,0],q[:,4],q[:,5],q[:,6],J,c[:,0],c[:,2],c[:,3]))
            a,b=cols(aa),cols(bb);scale=np.maximum(1.,np.max(np.maximum(abs(a),abs(b)),axis=0))
            err=np.max(abs(b-a-scat),axis=0)/scale
            stats['max_independent_state_ledger']=max(stats['max_independent_state_ledger'],float(err.max()));stats['max_independent_liquid_ledger']=max(stats['max_independent_liquid_ledger'],float(err[7]))
        # Expensive independently bracketed nonlinear inversion only at sampled
        # steps, not used to steer acceptance; physical phase values per cell.
        if calls<=3 or calls%100==0 or seconds<1000:
            s0=independent.ent(r['old'],p,k);s1=independent.ent(r['transported'],p,k)
            ds=float(global_bilinear(A,s1-s0)/M)
            stats['max_area_G_delta_difference']=max(stats['max_area_G_delta_difference'],abs(ds-r['transport_delta']))
            stats['min_independent_area_delta']=min(stats['min_independent_area_delta'],ds)
            if act:
                e0=independent.ent(r['transported'],p,k,True);e1=independent.ent(r['final'],p,k,True)
                stats['min_independent_phase_delta']=min(stats['min_independent_phase_delta'],float(np.min((e1-e0)/r['final'][:,0])))
                T=independent.primitives(r['final'],p,k)[5];v=r['final'][:,6];s=r['final'][:,0];d=s-r['final'][:,5]
                pv=p.g*s*p.Rv*v/(p.R*d+p.Rv*v);es=thermo.psat(T,k);C=components(r['final'])[:,2 if k=='ice' else 3]
                defect=np.where(C>1.e-12,abs(pv/es-1),np.maximum(0,pv/es-1))
                stats['max_phase_saturation_defect']=max(stats['max_phase_saturation_defect'],float(np.max(defect)))
                stats['max_temperature_inversion_K']=max(stats['max_temperature_inversion_K'],float(np.max(abs(T-mod.quantities(r['final'],p)[2]))))
            stats['sampled_steps']+=1
    r,st=run(q,m,p,mod,seconds,active=act,high=high,kind=k,dtmax=100. if seconds<1000 else np.inf,liquid_reduced=reduced,on_step=audit)
    for k0 in ('min_independent_area_delta','min_independent_phase_delta'):
        if not np.isfinite(stats[k0]):stats[k0]=None
    return r,st,stats
records=[]
specs=[(1,'dry',600.,False,True,False),(1,'cold_vapour',600.,True,True,False),
(1,'cold_active',88775.,True,True,False),(2,'cold_active',3600.,True,True,False),
(1,'warm_active',600.,True,True,False),(1,'warm_active',3600.,True,True,True),
(2,'warm_active',600.,True,True,True),(1,'mixed_zero',600.,False,True,False),
(1,'all_ice',600.,False,True,False),(1,'all_ice',600.,True,True,False),
(1,'warm_mixed_liquid_zero',600.,False,False,True),(1,'warm_mixed_liquid_zero',600.,False,True,True),(2,'warm_mixed_liquid_zero',600.,False,True,True)]
for lev,name,sec,act,hi,red in specs:
    m=sp.Mesh(lev);q,k=cases(m,name);rec=dict(kind=k,name=name,n=m.n,seconds=sec,active=act,high=hi,liquid_reduced=red,initial_domain=domain(q));t=time.perf_counter()
    try:
        r,st,ind=guarded(q,m,k,sec,act,hi,red);rec.update(status='pass',ledger=st,independent=ind)
        if sec<=600:
            pg=replace(p,href=2312345.67);qg=q.copy();qg[:,4]+=pg.href*qg[:,5]
            rg,sg=run(qg,m,pg,Stable(k),sec,active=act,high=hi,kind=k,dtmax=100.,liquid_reduced=red)
            rg[:,4]-=pg.href*rg[:,5]
            rec['gauge_component_relative']=float(np.max(abs(r-rg)/np.maximum(1.,abs(r))))
            rec['gauge_step_counts']=[st['steps'],sg['steps']]
    except (RuntimeError,ValueError) as e:rec.update(status='fail closed',reason=str(e))
    rec['cpu_s']=time.perf_counter()-t;records.append(rec)
    print(json.dumps(rec),flush=True)
assert core_sha==hashlib.sha256(f.read_bytes()).hexdigest() and adapter_sha==hashlib.sha256(fa.read_bytes()).hexdigest()
print(json.dumps(dict(kind='source_identity',core_sha=core_sha,adapter_sha=adapter_sha)),flush=True)
