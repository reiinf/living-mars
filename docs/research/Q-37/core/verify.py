"""Reproducible, fail-fast thermal and flux-ledger controls. No installation."""
from thermo import *
from dataclasses import replace
import json
rng=np.random.default_rng(20261230)
SOL=88775.
p=Parameters(rotation=0)
m=Mesh(1); z=np.zeros(m.n)
q=state(636/p.g,210,m,p)
for axial in (False,True):
    r,l=run(q,z,m,p,SOL,axial=axial)
    assert np.array_equal(q,r)
# Independently sampled linear isentropic l=1 acoustic mode.
rows=[]
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n);s0=636/p.g;T0=210.;ep=1e-5;x=m.xyz[:,0]
    c2=p.gamma*p.R*T0;omega=np.sqrt(2*c2)/m.radius
    seconds=.25*np.pi/omega
    grad=np.array([1.,0,0])-x[:,None]*m.xyz
    sex=s0*(1+ep*x*np.cos(omega*seconds))
    uex=-c2*ep*np.sin(omega*seconds)/(m.radius*omega)*grad
    Tex=T0*(1+(p.gamma-1)*ep*x*np.cos(omega*seconds))
    vals=[]
    for work,axial in [(True,False),(False,False),(True,True)]:
        si=s0*(1+ep*x);Ti=T0*(si/s0)**(p.gamma-1)
        out,l=run(state(si,Ti,m,p),z,m,p,seconds,work=work,axial=axial)
        s,u,T,_=vars(out,p,z)
        vals.append(dict(work=work,axial=axial,sigma_L1_normalized=float(np.sum(m.area*abs(s-sex))/np.sum(m.area*abs(sex-s0))),velocity_L1_normalized=float(np.sum(m.area*np.linalg.norm(u-uex,axis=1))/np.sum(m.area*np.linalg.norm(uex,axis=1))),temperature_L1_normalized=float(np.sum(m.area*abs(T-Tex))/np.sum(m.area*abs(Tex-T0))),**l))
    rows.append(dict(cells=m.n,values=vals))
assert rows[-1]['values'][0]['sigma_L1_normalized']<rows[0]['values'][0]['sigma_L1_normalized']
assert rows[-1]['values'][0]['temperature_L1_normalized']<.1*rows[-1]['values'][1]['temperature_L1_normalized']
# accepted stage local ledger oracle, using scatter-add rather than Mesh.accumulate
def scatter(F,mesh):
    a=np.zeros(mesh.n)
    np.add.at(a,mesh.l,-F);np.add.at(a,mesh.r,F)
    return a/mesh.area
stage_max=np.zeros(4);stage_count=0
def check_flux(*,old_sigma,stage1_sigma,final_sigma,mass_flux1,mass_flux2,dt,mesh,
               energy_flux1,energy_flux2,heat1,heat2,old_energy,stage1_energy,final_energy):
    global stage_count
    stage_count+=1
    s1=old_sigma+dt*scatter(mass_flux1,mesh)
    s2=.5*(old_sigma+s1+dt*scatter(mass_flux2,mesh))
    E1=old_energy+dt*(scatter(energy_flux1,mesh)+heat1)
    E2=.5*(old_energy+E1+dt*(scatter(energy_flux2,mesh)+heat2))
    for i,(a,b) in enumerate([(s1,stage1_sigma),(s2,final_sigma),(E1,stage1_energy),(E2,final_energy)]):
        stage_max[i]=max(stage_max[i],np.max(abs(a-b))/np.max(abs(b)))
# exact heat integral + positive states in random runs, flat and terrain.
errors=np.zeros(3);max_j=0.;m=Mesh(2)
random_cases=24
for i in range(random_cases):
    p=Parameters(rotation=7.088e-5 if i%2 else 0,drag=2e-5 if i%3 else 0)
    s=rng.uniform(100,300,m.n);T=rng.uniform(170,250,m.n)
    u=rng.normal(0,8,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
    z=4000*m.xyz[:,0]-2000*m.xyz[:,2] if i%2 else np.zeros(m.n)
    Q0=rng.uniform(-30,70,m.n);Qd=rng.uniform(-20,20,m.n)/1800
    q=state(s,T,m,p,u,z)
    q,l=run(q,z,m,p,1800,heat=lambda t:Q0+Qd*t,on_flux=check_flux,axial=i%4>=2)
    analytic=float(m.area@(Q0*1800+Qd*1800**2/2))
    errors=np.maximum(errors,[abs(l['mass_relative']),abs(l['energy_relative_residual']),abs(l['heat_J']-analytic)/max(1,abs(analytic))])
    max_j=max(max_j,abs(l.get('axial_relative_residual',0.)))
    assert l['minT']>0 and l['min_sigma']>0
assert max(errors)<1e-12
assert max(stage_max)<1e-12 and max_j<1e-10
# Terrain equilibrium and gauge: adding constant to elevations changes only
# total E by mass*g*constant and common energy flux correspondingly.
p=Parameters(); terrain=[]
for lv in (1,2):
    m=Mesh(lv);z=6000*m.xyz[:,0]-3000*m.xyz[:,2]
    s=170*np.exp(-p.g*z/(p.R*210))
    q=state(s,210,m,p,z=z)
    for axial in (False,True):
        out,l=run(q,z,m,p,SOL,axial=axial)
        d=dict(cells=m.n,axial=axial,wind_max=float(np.max(np.linalg.norm(vars(out,p,z)[1],axis=1))),sigma_abs=float(np.max(abs(out[:,0]-s))),T_abs=float(np.max(abs(vars(out,p,z)[2]-210))),**l)
        assert d['wind_max']<1e-9 and d['sigma_abs']<1e-9 and d['T_abs']<1e-9
        terrain.append(d)
m=Mesh(2);z=3400*m.xyz[:,0]-800*m.xyz[:,2]
s=170+rng.uniform(-5,5,m.n);T=210+rng.uniform(-5,5,m.n)
u=rng.normal(0,3,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
offset=1300.;gauges=[]
for axial in (False,True):
    a,l=run(state(s,T,m,p,u,z),z,m,p,1800,axial=axial)
    b,k=run(state(s,T,m,p,u,z+offset),z+offset,m,p,1800,axial=axial)
    b[:,4]-=b[:,0]*p.g*offset
    gauge=float(np.max(abs(a-b))/np.max(abs(a)))
    gauge_s=float(np.max(abs(a[:,0]-b[:,0]))/max(a[:,0]))
    gauge_m=float(np.max(abs(a[:,1:4]-b[:,1:4]))/max(1,np.max(abs(a[:,1:4]))))
    assert max(gauge,gauge_s,gauge_m)<1e-12
    gauges.append(dict(axial=axial,total=gauge,mass=gauge_s,momentum=gauge_m))
# Terrain non-equilibrium: initially stationary constant column mass and
# uniform T on sloping terrain must accelerate broadly downslope.
q=state(170,210,m,replace(p,rotation=0),z=z);projs=[]
for axial in (False,True):
    rec=Reconstruction(m,axial=axial);rhs,F,H=rec.calc(q,z,replace(p,rotation=0))
    grad=np.array([3400.,0.,-800.])-z[:,None]*m.xyz
    expected=-p.g*170*grad/m.radius
    proj=float(np.sum(m.area*np.sum(rhs[:,1:4]*expected,axis=1))/np.sum(m.area*np.sum(expected**2,axis=1)))
    assert .8<proj<1.2
    projs.append(dict(axial=axial,projection=proj))
print(json.dumps(dict(rest_bitwise=True,acoustic=rows,random_cases=random_cases,max_relative_mass_energy_heat=errors.tolist(),
    max_random_axial_residual=max_j,accepted_stage_callbacks=stage_count,stage_local_ledger_max_relative=stage_max.tolist(),
    terrain_rest=terrain,altitude_gauge_relative=gauges,initial_slope_force_projection=projs),indent=2))
