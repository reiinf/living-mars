"""Independent finite phase and caloric closure verification."""
import numpy as np,json
from dataclasses import replace
from types import SimpleNamespace
import thermo as t
p=t.Parameters();rng=np.random.default_rng(45143);out={}
# Source-quoted independent IAPWS0Pa cp table (Feistel&Wagner 2006 Table13).
Ts=np.arange(160.,271.,10.);ref=np.array([1293.52,1361.23,1429.54,1498.58,1568.37,1638.88,1710.04,1781.81,1854.09,1926.85,2000.,2073.49])
pred=t.phase_cp(Ts,'ice',p)
out['ice_cp_reference']=[dict(T=float(a),reference=float(b),predicted=float(c),old_constant=1500.,relative=float((c-b)/b)) for a,b,c in zip(Ts,ref,pred)]
out['ice_cp_new_max_relative']=float(np.max(abs(pred-ref)/ref));out['ice_cp_old_max_relative']=float(np.max(abs(1500.-ref)/ref))
# Check Gibbs identity using independent finite differences and entropy equality, both phases.
der=[]
for k,grid in [('ice',np.linspace(155.1,273.,153,dtype=np.longdouble)),('liquid',np.linspace(273.2,309.9,153,dtype=np.longdouble))]:
    eps=np.longdouble('.00001');h=t.phase_enthalpy(grid,k,p);hv=t.phase_enthalpy(grid,'vapour',p)
    c=t.phase_cp(grid,k,p);s=t.phase_entropy(grid,k,p);sv=t.phase_entropy(grid,'vapour',p)
    dH=(t.phase_enthalpy(grid+eps,k,p)-t.phase_enthalpy(grid-eps,k,p))/(2*eps)
    dS=(t.phase_entropy(grid+eps,k,p)-t.phase_entropy(grid-eps,k,p))/(2*eps)*grid
    dlp=(t.logp(grid+eps,k)-t.logp(grid-eps,k))/(2*eps)*p.Rv*grid**2
    exact_mu=(hv-h)-grid*(sv-s-p.Rv*(t.logp(grid,k)-t.logp(p.tref,'ice')))
    der.append(dict(kind=k,max_cp_derivative_relative=float(np.max(abs(dH-c)/c)),max_Tds_derivative_relative=float(np.max(abs(dS-c)/c)),max_clapeyron_relative=float(np.max(abs(dlp-(hv-h))/(hv-h))),max_chemical_potential_abs=float(np.max(abs(exact_mu)))))
out['thermodynamic_identities']=der
out['triple']=dict(psat_ice=float(t.psat(t.TM)),psat_liquid=float(t.psat(t.TM,'liquid')),liquid_log_offset=t.LIQUID_LOG_OFFSET,latent_fusion=float(t.phase_enthalpy(t.TM,'liquid',p)-t.phase_enthalpy(t.TM,'ice',p)),entropy_fusion=float(t.phase_entropy(t.TM,'liquid',p)-t.phase_entropy(t.TM,'ice',p)))
# Repeat Q43 midpoint pressure initial conditions, old pressure saturation vs old cp-consistent saturation.
def old_compatible(T):
    Rv=p.Rv;dc=1871.5-1500.;Lv0=2.834e6-dc*180
    return t.psat(180)*np.exp((dc*np.log(T/180)+Lv0*(1/180-1/T))/Rv)
rows=[]
for T in [155.1,160,165,170,175,180,185,190,195,200,210,220,230,240,249.9]:
    mk=t.psat(T);cs=old_compatible(T);target=(mk*cs)**.5;s=170.;w=2.;v=p.R*(s-w)*target/(p.Rv*(p.g*s-target))
    if not 0<v<w:
        rows.append(dict(T=T,status='finite-stock exclusion',vapour_required=float(v)));continue
    q=t.state(s,T,w,v,SimpleNamespace(n=1),p);r=t.phase(q,p);TT=t.quantities(r,p)[2][0]
    rows.append(dict(T=T,status='tested',initial_v=float(v),delta_v=float(r[0,6]-q[0,6]),delta_T=float(TT-T),
        entropy_pressure_delta=float(t.entropy_pressure(r,p)[0]-t.entropy_pressure(q,p)[0]),
        fixed_conserved=bool(np.array_equal(q[:,:6],r[:,:6])),saturation_relative=float(abs(t.partial_pressure(r,p)[0]/t.psat(TT)-1.))))
out['Q43_reproduced_initials']=rows
# Actual random finite phase equilibrium. Same water mass, E, momentum; test
# local entropy maximum for 101 arbitrary v candidates inside valid T domain.
records=[];reject=0;bad=0;max_entropy_defect=0.;min_delta=1.e99;max_sat=0.;max_gauge=0.;max_idempot=0.;checked=0;max_E_reconstruct=0.
for k in range(300):
    s=10**rng.uniform(1,3.8);w=s*rng.uniform(0,.01)
    if k%13==0:w=0.
    v=w*rng.uniform(0,1)
    if k%5==0:v=0.
    if k%7==0:v=w
    T=rng.uniform(167.,224.);u=rng.normal(0,20,(1,3))
    q=t.state(s,T,w,v,SimpleNamespace(n=1),p,u)
    try:r=t.phase(q,p)
    except ValueError as e:reject+=1;records.append(dict(case=k,status='outside equilibrium bracket',reason=str(e)));continue
    TT=t.quantities(r,p)[2][0];assert np.array_equal(q[:,:6],r[:,:6])
    eqS=t.entropy_pressure(r,p)[0];initS=t.entropy_pressure(q,p)[0];dS=float(eqS-initS);min_delta=min(min_delta,dS)
    if dS < -1e-9:bad+=1
    pp=t.partial_pressure(r,p)[0];es=t.psat(TT);isice=r[0,5]-r[0,6]>0
    sat=float(abs(pp/es-1) if isice else max(0.,pp/es-1));max_sat=max(max_sat,sat)
    rebuilt=t.state(s,TT,w,r[0,6],SimpleNamespace(n=1),p,u)
    max_E_reconstruct=max(max_E_reconstruct,float(abs(rebuilt[0,4]-r[0,4])/max(1.,abs(r[0,4]))))
    # include neighbors near equilibrium; exact zero tested as endpoint.
    for vt in np.r_[np.linspace(0,w,101),np.clip(r[0,6]+np.array([-1e-3,-1e-6,1e-6,1e-3])*w,0,w)]:
        a=q.copy();a[0,6]=vt
        try:Sa=t.entropy_pressure(a,p)[0]
        except ValueError:continue
        checked+=1;max_entropy_defect=max(max_entropy_defect,float(Sa-eqS))
    pg=replace(p,href=2312345.67);qg=q.copy();qg[:,4]+=pg.href*w
    rg=t.phase(qg,pg);tg=t.quantities(rg,pg)[2][0]
    max_gauge=max(max_gauge,float(max(abs(rg[0,6]-r[0,6])/max(1.,abs(r[0,6])),abs(tg-TT)/max(1.,abs(TT)))))
    rr=t.phase(r,p);max_idempot=max(max_idempot,float(abs(rr[0,6]-r[0,6])/max(1.,abs(r[0,6]))))
    records.append(dict(case=k,status='pass',dS_J_m2K=dS,saturation_defect=sat,T=TT,initial_water=w,final_v=float(r[0,6])))
assert bad==0 and max_entropy_defect<1e-7 and max_sat<1e-10 and max_gauge<1e-10
out['random_cold']=dict(cases=300,reject_outside_bracket=reject,negative_entropy_beyond_tolerance=bad,min_entropy_delta_J_m2K=min_delta,max_entropy_sampling_defect_J_m2K=max_entropy_defect,feasible_candidate_samples=checked,max_saturation_or_supersaturation_relative=max_sat,max_gauge_relative=max_gauge,max_idempotent_relative=max_idempot,max_reconstructed_energy_relative=max_E_reconstruct,records=records)
# Warm branch: finite high pressure triplet, sub-triple, triple plateau, warm liquid,
# low-pressure all-vapour, and absence of liquid when insufficient mass.
pw=replace(p,Tmax=310.)
warm=[]
def ent(T,s,w,v,i,l):return pw.cp*(s-w)*T+v*t.phase_enthalpy(T,'vapour',pw)+ (i*t.phase_enthalpy(T,'ice',pw) if i else 0)+(l*t.phase_enthalpy(T,'liquid',pw) if l else 0)
def calc(T,s,w,x=0):
    kind='ice' if T<=t.TM else 'liquid';v=float(t.sat_v(T,s,w,pw,kind));i=(w-v)*(1-x) if T<=t.TM else 0.;l=(w-v)*x if T<=t.TM else w-v
    H=ent(T,s,w,v,i,l);rr=t.warm_equilibrium(s,w,H,pw);TT,vv,ii,ll=rr
    return dict(initial_T=T,s=s,w=w,initial=[v,i,l],equilibrium=[TT,vv,ii,ll],energy_relative=float((ent(TT,s,w,vv,ii,ll)-H)/max(1.,abs(H))),mass_residual=vv+ii+ll-w)
for s,w in [(100,10),(170,2),(1000,300),(2000,800)]:
    for T in (250.,t.TM,289.,305.):
        for x in ([0.,.25,.5,.75,1.] if T==t.TM else [0.]):warm.append(calc(T,s,w,x))
assert max(abs(r['energy_relative']) for r in warm)<2e-14 and max(abs(r['mass_residual']) for r in warm)<1e-12
out['warm_parcels']=warm
# Guard checks: explicit out-of-domain etc.
guard=[]
for name,op in [
    ('liq below triple',lambda:t.psat(250,'liquid')),('ice above triple',lambda:t.psat(300,'ice')),
    ('negative gas mass',lambda:t.state(100,190,10,-1,SimpleNamespace(n=1),p)),
    ('nonfinite parameter',lambda:t.Parameters(href=float('nan'))),('cold layout warm domain',lambda:t.state(100,200,0,0,SimpleNamespace(n=1),pw)),
    ('warm invalid stock',lambda:t.warm_equilibrium(100,110,1e7,pw)),
]:
    try:op();guard.append([name,False])
    except ValueError:guard.append([name,True])
assert all(z[1] for z in guard)
out['guard']=guard
print(json.dumps(out,indent=2))
