"""Independent actual Q45 old-caloric sphere entropy derivative and heldout phase audit."""
from pathlib import Path
import importlib.util,sys,json,hashlib
import numpy as np
from dataclasses import replace
root=Path(__file__).resolve().parents[2]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);obj=importlib.util.module_from_spec(spec);sys.modules[name]=obj;spec.loader.exec_module(obj);return obj
qfile=root/'Q-45'/'sphere'/'core.py';sp=module('q45_old_caloric_thermo_review',qfile)
orac=module('q43_entropy_independent_review',root/'Q-43'/'entropy'/'oracle.py')
rng=np.random.default_rng(45145)
p=sp.Parameters();records=[]
# Arbitrary smooth, exact stationary, rough and tiny perturbations using positive
# vapour throughout or pure dry only; no source/heat.
for k in range(24):
    m=sp.Mesh(1 if k<14 else 2 if k<22 else 3);x=m.xyz[:,0];s=170*(1+.015*x);T=210+.1*m.xyz[:,1]
    u=12*np.cross([0.,0.,1.],m.xyz)
    if k%4==0:w=np.zeros(m.n);v=w.copy()
    elif k%4==1:w=s*.0002;v=w.copy()
    elif k%4==2:w=s*(.0007+.0003*x);v=w*(.4+.2*m.xyz[:,1])
    else:w=s*rng.uniform(.0001,.001,m.n);v=w*rng.uniform(.01,1,m.n)
    if k%3==0:
        q=sp.state(s*(1+rng.uniform(-.02,.02,m.n)),T+rng.uniform(-2,2,m.n),w,v,m,p,u+rng.normal(0,.1,(m.n,3)))
    else:q=sp.state(s,T,w,v,m,p,u)
    q[:,1:4]-=np.sum(q[:,1:4]*m.xyz,axis=1)[:,None]*m.xyz
    for high in (False,True):
        rec=sp.Reconstruction(m,high=high)
        try:
            rhs,F,cl=rec.calc(q,p)
            if np.all(q[:,6]==0):
                # exact absent vapor, use Q43 derivative limiting form in d,E,m
                sig,uu,dd,vvv,ii,CC,rdd,rvv,RR,hh,TT=orac.primitives(q,p)
                gg=np.zeros_like(q,dtype=np.longdouble);gg[:,0]=p.cp*(np.log(TT/p.tref)-1)+np.sum(uu*uu,axis=1)/2/TT-p.R*(np.log(dd)+1);gg[:,1:4]=-uu/TT[:,None];gg[:,4]=1/TT
            else:gg=orac.gradient_area(q,p)
            a=np.asarray(m.area,dtype=np.longdouble)
            actual=np.sum(a*np.sum(gg*rhs,axis=1));pair=rec.last['pair_entropy_rate'];scale=np.sum(a*np.sum(abs(gg*rhs),axis=1))+abs(pair)+rec.last['entropy_scale']
            pg=replace(p,href=2312345.67);qg=q.copy();qg[:,4]+=pg.href*qg[:,5]
            rg,Fg,_=sp.Reconstruction(m,high=high).calc(qg,pg)
            rg[:,4]-=pg.href*rg[:,5];Fg[:,1]-=pg.href*Fg[:,2]
            # Component-normalized, absolute floor 1 for actual face fluxes and
            # 1e-10 for per-second extensive RHS near equilibrium.
            gauge_rhs=float(np.max(abs(rhs-rg)/np.maximum(1e-10,abs(rhs))))
            gauge_flux_arr=abs(F-Fg)/np.maximum(1.,abs(F))
            gauge_flux=float(np.max(gauge_flux_arr))
            ij=np.unravel_index(gauge_flux_arr.argmax(),F.shape)
            gauge_flux_max=[list(map(int,ij)),float(F[ij]),float(Fg[ij]),float(abs(F[ij]-Fg[ij])),float(np.max(abs(F[:,ij[1]])))]
            gauge_flux_characteristic=float(np.max(np.max(abs(F-Fg),axis=0)/np.maximum(1.,np.max(abs(F),axis=0))))
            records.append(dict(case=k,cells=m.n,high=high,status='pass',independent_entropy_rate=float(actual),pair_entropy_rate=pair,relative_identity=float((actual-pair)/max(1.,scale)),relative_sign=float(actual/max(1.,scale)),gauge_rhs_component=gauge_rhs,gauge_flux_component=gauge_flux,gauge_flux_max=gauge_flux_max,gauge_flux_characteristic=gauge_flux_characteristic,metric=rec.last))
        except RuntimeError as e:records.append(dict(case=k,cells=m.n,high=high,status='fail closed',reason=str(e)))
# Mixed exact-zero vapour guard; and explicit old caloric phase counterexample.
m=sp.Mesh(1);w=np.full(m.n,.01);w[0]=0.;q=sp.state(170.,210.,w,w,m,p)
try:sp.Reconstruction(m,high=True).calc(q,p);guard=False
except RuntimeError:guard=True
T=230.;s=170.;w=2.;pstar=orac.empirical_psat(T);pcs=orac.compatible_psat(T,p);pv=np.sqrt(pstar*pcs);v=float(p.R*(s-w)*pv/(p.Rv*(p.g*s-pv)));q=sp.state(s,T,w,v,m,p)
r=sp.phase(q,p);dS=orac.entropy_pressure(r,p)-orac.entropy_pressure(q,p)
passes=[x for x in records if x['status']=='pass']
print(json.dumps(dict(source_sha256=hashlib.sha256(qfile.read_bytes()).hexdigest(),cases=len(records),passes=len(passes),max_independent_relative_identity=max(abs(x['relative_identity']) for x in passes),min_independent_relative_rate=min(x['relative_sign'] for x in passes),max_gauge_rhs_component=max(x['gauge_rhs_component'] for x in passes),max_gauge_flux_component=max(x['gauge_flux_component'] for x in passes),max_gauge_flux_characteristic=max(x['gauge_flux_characteristic'] for x in passes),mixed_exact_zero_guard=guard,old_phase_entropy_delta_at230_J_m2K=float(dS[0]),records=records),indent=2))
