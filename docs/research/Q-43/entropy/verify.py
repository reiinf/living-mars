from pathlib import Path
import importlib.util,sys,json
from dataclasses import replace
import numpy as np
from oracle import *
ROOT=Path(__file__).resolve().parents[2]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);obj=importlib.util.module_from_spec(spec);sys.modules[name]=obj;spec.loader.exec_module(obj);return obj
q41path=ROOT/'Q-41'/'moist-core'/'coupled.py'
base=module('q41_moist_entropy',q41path)
p=base.Parameters();m=base.Mesh(1);rng=np.random.default_rng(4331)
stats={}
# Independent extensive primitive oracle vs existing state function and exact EOS.
q=base.state(170+rng.uniform(-15,15,m.n),rng.uniform(170,230,m.n),rng.uniform(.1,.5,m.n),rng.uniform(.001,.08,m.n),m,p)
s,u,d,v,i,C,rd,rv,R,h,T=primitives(q,p)
stats['max_pressure_difference_Pa_m']=float(np.max(abs(R*T-base.quantities(q,p)[3])))
# Concavity under arbitrary conservative mixes and phase-zero endpoints.
min_jensen=1e9;min_pressure=1e9;min_tadmor=1e9;max_fd=0.;max_compat=0.
for k in range(500):
    a=rng.uniform(.01,2,3); b=rng.uniform(.01,2,3)
    if k%4==0:a[1]=0
    if k%5==0:b[2]=0
    z=rng.uniform(.01,.99)
    def single(ms,T,u):
        d,v,i=ms;s=d+v+i;u=np.array(u,dtype=LD);C=p.cp*d+p.cpv*v+p.ci*i
        return np.r_[s,s*u,C*T+p.Lv0*v+p.href*(v+i)+s*np.sum(u*u)/2,v+i,v].astype(LD)
    A=single(a,rng.uniform(165,240),rng.normal(0,20,3));B=single(b,rng.uniform(165,240),rng.normal(0,20,3));X=z*A+(1-z)*B
    min_jensen=min(min_jensen,float(entropy_area(X,p)-z*entropy_area(A,p)-(1-z)*entropy_area(B,p)))
    if a[1]>0 and a[2]>0:
        g=gradient_area(A,p)
        # central FD in tangent extensive coordinates (independent longdouble).
        dq=rng.normal(size=7)*np.array([.01,.01,.01,.01,100.,.01,.01])
        eps=LD('1e-4');fd=(entropy_area(A+eps*dq,p)-entropy_area(A-eps*dq,p))/(2*eps)
        max_fd=max(max_fd,float(abs(fd-g@dq)/max(LD(1),abs(fd))))
        ep=LD('1e-6');fp=(entropy_pressure(A+ep*np.eye(7,dtype=LD)[6],p)-entropy_pressure(A-ep*np.eye(7,dtype=LD)[6],p))/(2*ep)
        max_compat=max(max_compat,float(abs(fp-pressure_phase_derivative(A,p))/max(LD(1),abs(fp))))
    # Planar one-direction entropy potential: v_eta·F−F_eta=R u_n.
    if a[1]>0:
        ss,uu,dd,vv,ii,CC,rdd,rvv,RR,hh,TT=primitives(A,p)
        un=uu[0];flux=A*un;flux[1]+=RR*TT;flux[4]+=RR*TT*un
        res=-gradient_area(A,p)@flux+entropy_area(A,p)*un-RR*un
        min_tadmor=min(min_tadmor,float(-abs(res)))
stats.update(min_frozen_Jensen_J_m2K=min_jensen,max_area_gradient_FD_relative=max_fd,
  max_pressure_phase_gradient_FD_relative=max_compat,max_planar_entropy_potential_abs=-min_tadmor)
# Specific convexity counterexample for base-pressure S: fixed d,v,T, added ice.
A=single([1,.01,.0],200,[0,0,0]);B=single([1,.01,1.],200,[0,0,0]);X=(A+B)/2
stats['pressure_nonconcavity_midpoint_gap']=float(entropy_pressure(X,p)-.5*(entropy_pressure(A,p)+entropy_pressure(B,p)))
# Robust phase-mismatch test: initialize supersaturation against empirical but undersaturated vs compatible, or reverse.
# Choose fully cloudy near-pressure equilibrium at given T, fixed sigma=170. Fix water so dry>0.
phase_rows=[]
for T0 in [155.1,160,165,170,175,180,185,190,195,200,210,220,230,240,249.9]:
    mk=float(empirical_psat(T0));cs=float(compatible_psat(T0,p));target=(mk*cs)**.5
    sig=170.; w0=2.; d0=sig-w0
    v0=p.R*d0*target/(p.Rv*(p.g*sig-target))
    if not 0<v0<w0:continue
    q=base.state(sig,T0,w0,v0,m,p)
    r=base.phase(q,p)
    phase_rows.append(dict(T=T0,empirical_Pa=mk,compatible_Pa=cs,ratio=cs/mk,
        vapour_change_kg_m2=float(r[0,6]-q[0,6]),pressure_entropy_delta_J_m2K=float(entropy_pressure(r,p)[0]-entropy_pressure(q,p)[0]),
        area_entropy_delta_J_m2K=float(entropy_area(r,p)[0]-entropy_area(q,p)[0]),
        unchanged_extensives=bool(np.array_equal(q[:,:6],r[:,:6]))))
stats['phase']=phase_rows
Ts=np.linspace(155,250,951)
ratio=compatible_psat(Ts,p)/empirical_psat(Ts)
stats['pressure_curve_relative_range']=[float(np.min(ratio-1)),float(np.max(ratio-1))]
# Exact reproduced Q41 all-vapour counterexample, independent entropy both forms.
out=[]
for cap in (float('inf'),30.):
    m=base.Mesh(3);fw=.0002;re=p.R*(1-fw)+p.Rv*fw;ce=p.cp*(1-fw)+p.cpv*fw
    pp=base.balanced.Parameters(R=re,cp=ce,g=p.g,rotation=p.rotation,drag=0.)
    bb=base.balanced.equilibrium(m,pp,20,210);s,u,T,_=base.balanced.vars(bb,pp)
    s=s*(1+.01*m.xyz[:,0]);q=base.state(s,T,s*fw,s*fw,m,p,u)
    r,info=base.run(q,m,p,3600,dtmax=cap)
    out.append(dict(dt_cap=None if np.isinf(cap) else cap,entropy_area_delta_J_kgK=weighted_delta(q,r,m,p),entropy_pressure_delta_J_kgK=weighted_delta(q,r,m,p,entropy_pressure),phase_zero=bool(np.array_equal(r[:,5],r[:,6])),ledger=info))
stats['Q41_counterexamples']=out
print(json.dumps(stats,indent=2))
