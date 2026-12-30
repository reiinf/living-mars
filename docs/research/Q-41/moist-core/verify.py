"""Independent stage and conservation checks, true Q39 dry/mixture oracle.
No external data or live IX. Single BLAS thread recommended.
"""
from coupled import *
import math,json
from dataclasses import replace
rng=np.random.default_rng(20261230);SOL=88775.

# Q39 actual dry operator compare, on nonuniform perturb + heat + drag.
dryrows=[]
for level in (1,2,3):
    m=Mesh(level);p=Parameters(rotation=7.088e-5,drag=1e-5);z=np.zeros(m.n)
    x=m.xyz[:,0];s=170+4*x;T=200+2*x;u=np.cross([0,0,1.],m.xyz)*6
    q=state(s,T,0,0,m,p,u);r,l=run(q,m,p,3600,heat=lambda t:12*x)
    a,b=balanced.run(balanced.state(s,T,m,p,u),z,m,p,3600,heat=lambda t:12*x)
    rel=np.max(abs(r[:,:5]-a),axis=0)/np.maximum(1,np.max(abs(a),axis=0))
    assert max(rel)<3e-11 and l['steps']==b['steps']
    dryrows.append(dict(cells=m.n,steps=l['steps'],relative_component_errors=rel.tolist(),ledger=l))

# Analytic constant-composition atmosphere, mapping to balanced dry at R*,Cp*.
# Ice frozen only; active cases all vapour with strict unsaturation. Composition
# and water enthalpy reference are preserved, not reinitialized each step.
equilibria=[];comparison=[]
for level in (1,2,3):
    m=Mesh(level)
    for U,T,fw,fv,act in [(20,220,.0002,.0002,True),(-8,225,.0004,.0004,True),(35,210,.002,.001,False),(0,190,.001,0,False)]:
        p=Parameters();re=p.R*(1-fw)+p.Rv*fv;ce=p.cp*(1-fw)+p.cpv*fv+p.ci*(fw-fv)
        pe=balanced.Parameters(R=re,cp=ce,g=p.g,rotation=p.rotation,drag=p.drag,cfl=p.cfl)
        qb=balanced.equilibrium(m,pe,U,T);s,u,t,_=balanced.vars(qb,pe)
        q=state(s,t,s*fw,s*fv,m,p,u);secs=SOL if level<3 else SOL/4
        if act:assert np.max(partial_pressure(q,p)/psat(t))<1
        out,info=run(q,m,p,secs,active=act)
        sm,um,tm,*_=quantities(out,p);A=m.area
        wind=float(np.sqrt(A@np.sum((um-u)**2,axis=1)/A.sum()));terr=float(np.max(abs(tm-t)));sigma=float(np.max(abs(sm-s)/s))
        comp=max(float(np.max(abs(out[:,5]/sm-fw))),float(np.max(abs(out[:,6]/sm-fv))))
        assert wind<1e-9 and terr<1e-8 and sigma<1e-10 and comp<1e-12
        assert abs(info['axial_characteristic_relative_residual'])<1e-12 and max(abs(info[k]) for k in ('total_relative','dry_relative','water_relative','energy_relative_residual'))<1e-11
        equilibria.append(dict(cells=m.n,U=U,T=T,wfrac=fw,vfrac=fv,phase_active=act,seconds=secs,wind_rms=wind,T_max_abs=terr,sigma_max_rel=sigma,composition_max_abs=comp,ledger=info))
    # General disturbed same-composition all-vapour, exact map includes fixed
    # water latent offset per mass as energy gauge; active stays unsaturated.
    p=Parameters();fw=fv=.0002;re=p.R*(1-fw)+p.Rv*fv;ce=p.cp*(1-fw)+p.cpv*fv
    pe=balanced.Parameters(R=re,cp=ce,g=p.g,rotation=p.rotation,drag=p.drag,cfl=p.cfl)
    qb=balanced.equilibrium(m,pe,20,225);s,u,t,_=balanced.vars(qb,pe);s=s*(1+.02*m.xyz[:,0]);u=u+3*np.cross([0,1.,0],m.xyz);t=t+2*m.xyz[:,1]
    q=state(s,t,s*fw,s*fv,m,p,u);bq=balanced.state(s,t,m,pe,u);r,l=run(q,m,p,3600);a,b=balanced.run(bq,np.zeros(m.n),m,pe,3600)
    a[:,4]+=a[:,0]*p.Lv0*fw
    rel=np.max(abs(r[:,:5]-a),axis=0)/np.maximum(1.,np.max(abs(a),axis=0));assert max(rel)<1e-10
    assert l['initial_phase_vapour_kg']==0 and abs(l['net_phase_vapour_kg'])<1
    comparison.append(dict(cells=m.n,component_relative_errors=rel.tolist(),active=True,gauge_J_per_kg=p.Lv0*fw,ledger=l))

# Saturated nonrotating uniform rest: active phase already equilibrated, ice
# does not pressure the EOS and cannot disappear from a motionless steady case.
m=Mesh(1);p=Parameters(rotation=0);q=phase(state(170,190,.01,.01,m,p),p)
r,l=run(q,m,p,3600);rest=float(np.max(abs(r-q)));assert rest<1e-7 and l['peak_speed']<1e-10

# Actual stage books for s,E,w,v, J, dry and ice. Independent scatter-add and
# independent J definition (not solver axial_density). Reconstruct phases and
# both drag impulses; metric term only in J. Gross donor positivity separately.
errors=np.zeros(7);callbacks=0;metric_total=0.;species_min=1e9
p=Parameters();jcheck=lambda q,m: m.radius*(q[:,2]*m.xyz[:,0]-q[:,1]*m.xyz[:,1])+p.rotation*m.radius**2*(1-m.xyz[:,2]**2)*q[:,0]

def audit(previous,old,stage1_raw,stage1,stage2_raw,final_raw,final,flux1,flux2,heat1,heat2,dt,mesh,phase0,phase1,phase2,j_source1,j_source2,drag_j1,drag_j2):
    global callbacks,errors,metric_total,species_min
    callbacks+=1
    def to_state(x):return np.column_stack((x[:,0],x[:,4],x[:,5],x[:,6],jcheck(x,mesh),x[:,0]-x[:,5],x[:,5]-x[:,6]))
    def tendency(F,Q,J):
        ar=np.zeros((mesh.n,7));np.add.at(ar,mesh.l,-F);np.add.at(ar,mesh.r,F)
        ar/=mesh.area[:,None];ar[:,1]+=Q;ar[:,4]+=J
        return ar
    def addphase(x,d):
        x=x.copy();x[:,3]+=d;x[:,6]-=d;return x
    def err(got,want):
        global errors
        errors=np.maximum(errors,np.max(abs(got-want),axis=0)/np.maximum(1.,np.max(abs(want),axis=0)))
    for state0,F in ((old,flux1),(stage1,flux2)):
        assert np.array_equal(F[:,5],F[:,0]-F[:,2]) and np.array_equal(F[:,6],F[:,2]-F[:,3])
        inv=np.column_stack((state0[:,0],state0[:,0]-state0[:,5],state0[:,6],state0[:,5]-state0[:,6]))
        outgoing=np.zeros_like(inv);sel=F[:,[0,5,3,6]]
        np.add.at(outgoing,mesh.l,np.maximum(sel,0.));np.add.at(outgoing,mesh.r,np.maximum(-sel,0.))
        assert np.all(dt*outgoing/mesh.area[:,None]<=inv)
    prev=to_state(previous);x=addphase(prev,phase0);x[:,4]+=drag_j1
    err(to_state(old),x)
    y=x+dt*tendency(flux1,heat1,j_source1);err(to_state(stage1_raw),y)
    yy=addphase(y,phase1);err(to_state(stage1),yy)
    z=yy+dt*tendency(flux2,heat2,j_source2);err(to_state(stage2_raw),z)
    f=.5*(x+z);err(to_state(final_raw),f)
    ff=addphase(f,phase2);ff[:,4]+=drag_j2;err(to_state(final),ff)
    metric_total=max(metric_total,abs(float(mesh.area@(dt*.5*(j_source1+j_source2))))/max(1.,float(mesh.area@abs(jcheck(old,mesh)))))
    for q in (previous,old,stage1_raw,stage1,stage2_raw,final_raw,final):
        species_min=min(species_min,float(np.min(np.column_stack((q[:,0]-q[:,5],q[:,6],q[:,5]-q[:,6])))))

randomrows=[]
for i in range(10):
    m=Mesh(1 if i<8 else 2);p=Parameters(rotation=7.088e-5 if i%2 else 0,drag=2e-5 if i%3 else 0)
    s=rng.uniform(160,180,m.n);t=rng.uniform(193,221,m.n);w=s*rng.uniform(2e-5,.002,m.n);v=w*rng.uniform(0,1,m.n)
    # Sharp void, all-vapour, all-ice neighbours included; no repair by clipping.
    if i>=6:
        w=np.where(m.xyz[:,0]>0,w,0.);v=np.where(m.xyz[:,1]>0,w,0.)
    u=rng.normal(0,3,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
    q=state(s,t,w,v,m,p,u);Q0=rng.uniform(-50,50,m.n);Qd=rng.uniform(-20,20,m.n)/1800
    out,l=run(q,m,p,1800,heat=lambda t:Q0+Qd*t,on_flux=audit)
    expected=float(m.area@(Q0*1800+Qd*1800**2/2))
    assert abs(l['heat_J']-expected)/max(1.,abs(expected))<1e-12
    assert max(abs(l[k]) for k in ('total_relative','dry_relative','water_relative','energy_relative_residual','vapour_budget_relative','axial_characteristic_relative_residual'))<1e-10
    assert l['max_supersaturation']<1e-10 and l['max_cloud_saturation_relative']<1e-10 and l['closure_relative']<1e-12
    randomrows.append(l)
assert max(errors)<1e-10 and species_min>=0

# Same water-energy gauge plus metric angular momentum, with actual evolving
# composition, not constant fraction. Negative and positive common shifts.
m=Mesh(1);p=Parameters();x=m.xyz[:,0];s=170.+2*x;w=.09+.03*x;v=.8*w
q=state(s,200+3*x,w,v,m,p);base,l=run(q,m,p,3600)
gauges=[]
for h in (-2e6,1.234567e6):
    pg=replace(p,href=h);qg=q.copy();qg[:,4]+=pg.href*w
    gauge,lg=run(qg,m,pg,3600);gauge[:,4]-=pg.href*gauge[:,5]
    rel=np.max(abs(gauge-base),axis=0)/np.maximum(1.,np.max(abs(base),axis=0));assert max(rel)<1e-10
    gauges.append(dict(offset=h,relative_components=rel.tolist()))
# The exact-zero inventory/sign guard is a structural rejection, not a
# time-step retry. Negative control deliberately requests vapor out of dry cell.
m=Mesh(1);p=Parameters();q=state(170,200,0,0,m,p);F=np.zeros((len(m.l),7));F[0,0]=F[0,2]=F[0,3]=1.
try:require_donor(q,F,1.,m)
except ZeroDonorError:zero_guard=True
else:raise AssertionError('zero constituent guard failed')
print(json.dumps(dict(zero_constituent_sign_guard=zero_guard,dry=dryrows,equilibria=equilibria,constant_composition_disturbance=comparison,uniform_saturated_rest_max_abs=rest,accepted_stage_callbacks=callbacks,
    stage_component_order=['mixture mass','energy','water','vapour','absolute axial J','dry','ice'],stage_relative_errors=errors.tolist(),max_local_metric_global_ratio=metric_total,minimum_species=species_min,random=randomrows,gauges=gauges),indent=2))
