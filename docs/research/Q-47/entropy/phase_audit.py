"""Independent direct nonlinear q8 phase projection, bracket/gauge/zero controls."""
from guard import module,ROOT,thermo,components,domain
from dataclasses import replace
import independent
import numpy as np,json,hashlib
f=ROOT/'Q-47'/'sphere'/'core.py';fa=f.with_name('thermo_adapter.py')
core_sha=hashlib.sha256(f.read_bytes()).hexdigest();adapter_sha=hashlib.sha256(fa.read_bytes()).hexdigest()
sp=module('q47_sphere_phase_audit',f);p=sp.Parameters(Tmin=155.,Tmax=310.);rng=np.random.default_rng(4701)
rows=[]
for k in ('ice','liquid'):
 for j in range(24):
    m=sp.Mesh(1 if j<16 else 2);x=m.xyz[:,0]
    if k=='ice':
        s=rng.uniform(140,200,m.n);T=rng.uniform(176,220,m.n);w=s*rng.uniform(0.,.002,m.n)
    else:
        s=rng.uniform(1400,3000,m.n);T=rng.uniform(280,300,m.n);w=s*rng.uniform(.05,.13,m.n)
    if j%7==0:w[x<0]=0
    v=thermo.sat_v(T,s,w,p,k)
    if j%3==0:v*=.998
    elif j%3==1:v=np.minimum(w,v*1.001)
    else:v=w.copy()
    if j%5==0:v[x>.2]=0
    l=w-v if k=='liquid' else np.zeros_like(w)
    u=12*np.cross([0.,0.,1.],m.xyz)
    q=sp.state(s,T,w,v,l,m,p,u);r0=dict(kind=k,case=j,n=m.n,initial=domain(q))
    try:
        r=sp.phase(q,p,k);assert np.array_equal(q[:,:6],r[:,:6]);assert np.min(components(r))>=0
        S0=independent.ent(q,p,k,True);S1=independent.ent(r,p,k,True);delta=(S1-S0)/s
        T1=independent.primitives(r,p,k)[5];Reconstructed=sp.quantities(r,p,kind=k)[2]
        rv=r[:,6];d=r[:,0]-w;pv=p.g*s*p.Rv*rv/(p.R*d+p.Rv*rv);es=thermo.psat(T1,k);c=components(r)[:,2 if k=='ice' else 3]
        maxsat=float(np.max(np.where(c>1e-12,abs(pv/es-1),np.maximum(0,pv/es-1))))
        pg=replace(p,href=2312345.67);qg=q.copy();qg[:,4]+=pg.href*w;rg=sp.phase(qg,pg,k)
        r0.update(status='pass',min_pressure_entropy_delta_J_kgK=float(delta.min()),max_saturation_relative=maxsat,max_T_oracle_K=float(np.max(abs(T1-Reconstructed))),
                  phase_gauge_component=float(np.max(abs(r[:,6:]-rg[:,6:])/np.maximum(1.,abs(r[:,6:])))),exact_conserved=True)
    except ValueError as e:
        r0.update(status='rejected',reason=str(e))
        if k=='liquid':
            # Independent full pure-H2O finite equilibrium at representative
            # failing cell, using actual conserved H and not the sphere branch.
            H=q[:,4]-.5*q[:,0]*np.sum((q[:,1:4]/q[:,0,None])**2,axis=1)
            vt=thermo.sat_v(np.full(m.n,thermo.TM),s,w,p,'liquid')
            Hlo=p.cp*(s-w)*thermo.TM+vt*thermo.phase_enthalpy(thermo.TM,'vapour',p)+(w-vt)*thermo.phase_enthalpy(thermo.TM,'liquid',p)
            mask=H<Hlo
            r0['count_below_warm_enthalpy_bracket']=int(mask.sum())
            if np.any(mask):
                ix=int(np.argmin(H-Hlo));r0['independent_full_equilibrium_rejected_cell']=list(map(float,thermo.warm_equilibrium(float(s[ix]),float(w[ix]),float(H[ix]),p)))
    rows.append(r0)
# Explicit unsupported dry/vapour/cold-warm mixture checks.
checks=[]
m=sp.Mesh(1);w=np.full(m.n,.01);l=np.zeros(m.n);v=w.copy();v[0]=0.;T=np.full(m.n,210.);q=sp.state(170.,T,w,v,l,m,p)
try:sp.Reconstruction(m,high=True,kind='ice').calc(q,p);checks.append(['mixed exact-zero vapour',False])
except RuntimeError:checks.append(['mixed exact-zero vapour',True])
# Strict actual negative ice state must fail the separate guard domain check.
q2=q.copy();q2[0,7]=q2[0,5]-q2[0,6]+1e-8
try:components(q2);checks.append(['negative represented ice',False])
except ValueError:checks.append(['negative represented ice',True])
q3=sp.state(170.,T,0.,0.,0.,m,p);r3=sp.phase(q3,p,'ice');checks.append(['dry phase bitwise invariant',bool(np.array_equal(q3,r3))])
assert all(z[1] for z in checks)
assert core_sha==hashlib.sha256(f.read_bytes()).hexdigest() and adapter_sha==hashlib.sha256(fa.read_bytes()).hexdigest()
res=[x for x in rows if x['status']=='pass']
print(json.dumps(dict(core_sha=core_sha,adapter_sha=adapter_sha,cases=len(rows),pass_count=len(res),max_phase_saturation=max(x['max_saturation_relative'] for x in res),min_phase_entropy=min(x['min_pressure_entropy_delta_J_kgK'] for x in res),max_inversion_T_K=max(x['max_T_oracle_K'] for x in res),max_gauge=max(x['phase_gauge_component'] for x in res),guards=checks,records=rows),indent=2))
