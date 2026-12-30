"""Independent algebraic/vapour-root and face-stage ledger checks.
No external data or live IX. Run with one BLAS thread.
"""
from moist import *
import math,json
from dataclasses import replace

p=Parameters(rotation=0);m=Mesh(0);rng=np.random.default_rng(20261230)

# Independent scalar solve in vapour MASS (not temperature/saturation mass),
# using explicit thermodynamic energy and base mole partial pressure.
def scalar_reference(q):
    s,mx,my,mz,E,w,v0=map(float,q);d=s-w
    KE=(mx*mx+my*my+mz*mz)/(2*s);H=E-KE
    def T(v):return (H-p.Lv0*v)/(p.cp*d+p.cpv*v+p.ci*(w-v))
    def f(v):
        t=T(v);pv=p.g*s*(p.Rv*v)/(p.R*d+p.Rv*v)
        es=math.exp(9.550426-5723.265/t+3.53068*math.log(t)-.00728332*t)
        return pv-es
    if w==0 or f(w)<=0:return w,T(w)
    lo=0.;hi=w
    for _ in range(70):
        mid=.5*(lo+hi)
        if f(mid)>0:hi=mid
        else:lo=mid
    v=.5*(lo+hi);return v,T(v)

n=0;worstV=worstT=worstEnergy=worstSat=0.;evap=cond=0
for k in range(30):
    s=rng.uniform(100,250,m.n);w=s*rng.uniform(0,.003,m.n);v=w*rng.uniform(0,1,m.n);t=rng.uniform(180,235,m.n)
    if k%3==0:v=w.copy() # condensation branch
    if k%3==1:v[:]=0 # sublimation branch
    q=state(s,t,w,v,m,p);a=phase(q,p);T=quantities(a,p)[2]
    for i in range(m.n):
        vv,tt=scalar_reference(q[i]);worstV=max(worstV,abs(vv-a[i,6]));worstT=max(worstT,abs(tt-T[i]));n+=1
    assert np.array_equal(a[:,:6],q[:,:6]);assert np.min(a[:,6])>=0 and np.max(a[:,6]-w)<=0
    ev=np.sum(a[:,6]>v+1e-12);co=np.sum(a[:,6]<v-1e-12);evap+=int(ev);cond+=int(co)
    prod=(p.cp*(s-w)+p.cpv*a[:,6]+p.ci*(w-a[:,6]))*T+p.Lv0*a[:,6]
    worstEnergy=max(worstEnergy,float(np.max(abs(prod-a[:,4])/a[:,4])))
    pp=partial_pressure(a,p);es=psat(T);cloud=w-a[:,6]>1e-13
    assert np.max(pp/es-1)<1e-10
    if cloud.any():worstSat=max(worstSat,float(np.max(abs(pp[cloud]/es[cloud]-1))))
    b=phase(a,p);assert np.max(abs(a[:,6]-b[:,6]))<2e-12
assert worstV<1e-10 and worstT<1e-9 and worstEnergy<1e-13 and worstSat<1e-10 and evap>0 and cond>0

# EOS: independent linear composition formula at equal T, sigma, momentum.
s=170.;t=205.;w=.002*s
qv=state(s,t,w,w,m,p);qi=state(s,t,w,0,m,p)
Pv=quantities(qv,p)[3];Pi=quantities(qi,p)[3]
assert np.max(abs(Pv-Pi-(p.Rv*w*t)))<1e-8
assert np.max(abs(partial_pressure(qi,p)))==0
assert np.max(abs(qv[:,4]-qi[:,4]-p.Ls*w-(p.cpv-p.ci)*(t-p.tref)*w))<1e-8

# Dry limit on actual Q37 core (non-uniform sigma/T/wind; rotation and heat).
dryrows=[]
for level in (1,2):
    m=Mesh(level);p=Parameters(rotation=7.088e-5,drag=1e-5)
    x=m.xyz[:,0];s=170+4*x;T=200+2*x;u=np.cross([0,0,1.],m.xyz)*6
    q=state(s,T,0,0,m,p,u);r,l=run(q,m,p,3600,heat=lambda t:12*x)
    a,b=dry.run(dry.state(s,T,m,p,u),np.zeros(m.n),m,p,3600,heat=lambda t:12*x)
    rel=np.max(abs(r[:,:5]-a),axis=0)/np.maximum(1,np.max(abs(a),axis=0))
    assert max(rel)<3e-11 and l['steps']==b['steps']
    dryrows.append(dict(cells=m.n,steps=l['steps'],relative_component_errors=rel.tolist()))
    const=state(170,200,0,0,m,p)
    assert np.array_equal(const,run(const,m,p,3600)[0])

# Independent scatter-add face-stage ledger, including explicitly diagnosed
# phase correction to vapour and only one external-energy source.
errors=np.zeros(4);callbacks=0;stage_phase_residual=0.;species_min=1e9

def audit(previous,old,stage1_raw,stage1,stage2_raw,final_raw,final,flux1,flux2,heat1,heat2,dt,mesh,phase0,phase1,phase2):
    global callbacks,errors,stage_phase_residual,species_min
    callbacks+=1
    keys=[0,4,5,6]
    def tendency(F,Q):
        ar=np.zeros((mesh.n,4));np.add.at(ar,mesh.l,-F);np.add.at(ar,mesh.r,F)
        ar/=mesh.area[:,None];ar[:,1]+=Q
        return ar
    y=old[:,keys]+dt*tendency(flux1,heat1)
    z=stage1[:,keys]+dt*tendency(flux2,heat2)
    f=.5*(old[:,keys]+z)
    for want,got in [(stage1_raw[:,keys],y),(stage2_raw[:,keys],z),(final_raw[:,keys],f)]:
        errors=np.maximum(errors,np.max(abs(got-want),axis=0)/np.maximum(1.,np.max(abs(want),axis=0)))
    yr=y.copy();yr[:,3]+=phase1;ff=f.copy();ff[:,3]+=phase2
    for want,got in [(stage1[:,keys],yr),(final[:,keys],ff)]:
        errors=np.maximum(errors,np.max(abs(got-want),axis=0)/np.maximum(1.,np.max(abs(want),axis=0)))
    for a,b,dp in [(old,previous,phase0),(stage1,stage1_raw,phase1),(final,final_raw,phase2)]:
        stage_phase_residual=max(stage_phase_residual,float(np.max(abs(a[:,6]-b[:,6]-dp))))
        # momentum rotates only after final thermo stage, all ledgers otherwise exact
        assert np.array_equal(a[:,[0,4,5]],b[:,[0,4,5]])
    for x in (old,stage1_raw,stage1,stage2_raw,final_raw,final):
        species_min=min(species_min,float(np.min(np.column_stack((x[:,0]-x[:,5],x[:,6],x[:,5]-x[:,6])))))

m=Mesh(1);randomrows=[]
for i in range(8):
    p=Parameters(rotation=7.088e-5 if i%2 else 0,drag=2e-5 if i%3 else 0)
    s=rng.uniform(160,180,m.n);T=rng.uniform(193,221,m.n);w=s*rng.uniform(2e-5,.002,m.n);v=w*rng.uniform(0,1,m.n)
    u=rng.normal(0,3,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
    q=state(s,T,w,v,m,p,u);Q0=rng.uniform(-50,50,m.n);Qd=rng.uniform(-20,20,m.n)/1800
    out,l=run(q,m,p,1800,heat=lambda t:Q0+Qd*t,on_flux=audit)
    expected=float(m.area@(Q0*1800+Qd*1800**2/2))
    assert abs(l['heat_J']-expected)/max(1.,abs(expected))<1e-12
    assert max(abs(l[k]) for k in ('total_relative','dry_relative','water_relative','energy_relative_residual','vapour_budget_relative'))<1e-11
    assert l['max_supersaturation']<1e-10 and l['max_cloud_saturation_relative']<1e-10
    randomrows.append(l)
assert max(errors)<1e-12 and stage_phase_residual==0 and species_min>=0

# Common water reference-energy gauge: shift by arbitrary constant per kg
# H2O (both phases). Dynamics and phase must be invariant; total E transforms
# exactly with water, which requires the same face Fw in enthalpy transport.
m=Mesh(1);p=Parameters(rotation=0);x=m.xyz[:,0];s=170.+2*x;w=.09+.03*x;v=.8*w
q=state(s,200+3*x,w,v,m,p);base,l=run(q,m,p,3600)
pg=replace(p,href=1.234567e6);qg=q.copy();qg[:,4]+=pg.href*w
gauge,lg=run(qg,m,pg,3600);gauge[:,4]-=pg.href*gauge[:,5]
gauge_rel=np.max(abs(gauge-base),axis=0)/np.maximum(1.,np.max(abs(base),axis=0))
assert max(gauge_rel)<1e-11

# Uniform unsaturated moisture and already-equilibrated icy mixtures are at rest.
rest=[]
for temp,water in [(220.,.01),(190.,.01)]:
    q=state(170,temp,water,water,m,p);q=phase(q,p)
    a,l=run(q,m,p,1800);b,l0=run(q,m,p,1800,active=False)
    assert np.max(abs(a-q))<2e-8 and np.max(abs(b-q))<2e-8 and max(l['peak_speed'],l0['peak_speed'])<1e-10
    rest.append(dict(T=temp,water=water,initial_ice=float(q[0,5]-q[0,6]),max_abs_change=float(np.max(abs(a-q))),max_wind=l['peak_speed']))

# Closed uniform parcel heat down and up, identical finite integrated energy;
# active and frozen mixture negative control. No motion/source water injection.
p=Parameters(rotation=0);m=Mesh(1);s=170.;w=.001*s;T0=220.
q=state(s,T0,w,w,m,p);assert np.array_equal(phase(q,p),q)
tsec=3600.;Q=-350.;a,l1=run(q,m,p,tsec,heat=lambda t:Q);b,l2=run(a,m,p,tsec,heat=lambda t:-Q)
f,lf=run(q,m,p,tsec,heat=lambda t:Q,active=False)
Tactive=quantities(a,p)[2];Tfrozen=quantities(f,p)[2];vactive=a[:,6]
assert np.min(Tactive-Tfrozen)>0 and np.max(vactive)<w and np.max(abs(b[:,6]-w))<1e-12
assert np.max(abs(b[:,4]-q[:,4])/q[:,4])<1e-12 and np.max(abs(quantities(b,p)[2]-T0))<1e-10
assert max(l1['peak_speed'],l2['peak_speed'],lf['peak_speed'])<1e-10
cycle=dict(surface_equivalent_pressure_Pa=p.g*s,water_kg_m2=w,initial_T=T0,heat_W_m2=Q,seconds_each=tsec,
           active_T_K=float(Tactive[0]),frozen_T_K=float(Tfrozen[0]),active_vapour_kg_m2=float(vactive[0]),
           frozen_vapour_kg_m2=float(f[0,6]),active_PI=float(quantities(a,p)[3][0]),frozen_PI=float(quantities(f,p)[3][0]),
           returned_T_K=float(quantities(b,p)[2][0]),returned_vapour_kg_m2=float(b[0,6]),cold=l1,warm=l2,frozen=lf)

# Domain controls (negative mass, melt extrapolation, dry zero water, overdraw heat).
rejected=0
for op in (lambda:state(170,260,.1,.1,m,p),lambda:state(170,210,.1,.2,m,p),lambda:state(170,210,-.1,0,m,p),lambda:state(170,210,171,0,m,p),lambda:psat(274)):
    try:op()
    except ValueError:rejected+=1
assert rejected==5
bad_config=0
for kwargs in ({'R':-1},{'cp':0},{'cp':100},{'g':-1},{'Rv':0},{'cpv':-1},{'cpv':100},{'ci':-1},{'Ls':-1},{'Ls':1},{'Tmin':100},{'Tmax':280},{'Tmin':220,'Tmax':200},{'tref':100},{'cfl':.5},{'drag':-1},{'rotation':float('nan')},{'href':float('inf')}):
    try:Parameters(**kwargs)
    except ValueError:bad_config+=1
assert bad_config==18
print(json.dumps(dict(scalar_oracle_cells=n,sublimating=evap,condensing=cond,max_vapour_error_kg_m2=worstV,max_T_error_K=worstT,max_energy_relative=worstEnergy,max_saturation_relative=worstSat,eos_controls=True,dry=dryrows,accepted_stage_callbacks=callbacks,
    stage_component_order=['mixture mass','energy','water mass','vapour mass'],stage_relative_errors=errors.tolist(),phase_bookkeeping_absolute=stage_phase_residual,minimum_species_kg_m2=species_min,random=randomrows,water_reference_gauge_relative_components=gauge_rel.tolist(),uniform_rest=rest,cycle=cycle,rejected_domains=rejected,rejected_parameters=bad_config),indent=2))
