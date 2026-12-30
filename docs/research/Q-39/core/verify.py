"""Reproducible local closure, equilibria, acoustics, perturbations and entropy challenge."""
from balanced import *
from dataclasses import replace
import json
SOL=88775.
P=Parameters()
rng=np.random.default_rng(20261230)

def relative_entropy(q,q0,z,m,p):
    """Stable Bregman defect at an equilibrium; nonnegative pointwise.
    For equal mass, absolute J, E, its integral equals S0-S up to rounding."""
    s,u,T,_=vars(q,p,z);s0,u0,T0,_=vars(q0,p,z)
    x=(T-T0)/T0;y=(s-s0)/s0
    def f(x): # x - log(1+x); stable at tiny x
        return np.where(abs(x)<1e-4,x*x*(.5-x/3+x*x/4-x**3/5),x-np.log1p(x))
    # (1+y) log(1+y) - y
    g=np.where(abs(y)<1e-4,y*y*(.5-y/6+y*y/12-y**3/20),(1+y)*np.log1p(y)-y)
    terms=s*p.cp*f(x)+s0*p.R*g+s*np.sum((u-u0)**2,axis=1)/(2*T0)
    return float(m.area@terms/(m.area@s0))

def dSdt(q,rhs,z,m,p):
    s,u,T,_=vars(q,p,z)
    vs=p.cp*np.log(T)-p.R*np.log(s)-p.cp-p.R+(.5*np.sum(u*u,axis=1)-p.g*z)/T
    v=np.column_stack((vs,-u/T[:,None],1/T))
    return float(m.area@np.sum(v*rhs,axis=1)/(m.area@s))

def scatter(F,m):
    x=np.zeros(m.n);np.add.at(x,m.l,-F);np.add.at(x,m.r,F);return x/m.area

stage_errors=np.zeros(6); stage_count=np.zeros(2,dtype=int)
def check(*,old_sigma,stage1_sigma,final_sigma,mass_flux1,mass_flux2,dt,mesh,
          energy_flux1,energy_flux2,heat1,heat2,old_energy,stage1_energy,final_energy):
    stage_count[0]+=1
    s1=old_sigma+dt*scatter(mass_flux1,mesh)
    s2=.5*(old_sigma+s1+dt*scatter(mass_flux2,mesh))
    E1=old_energy+dt*(scatter(energy_flux1,mesh)+heat1)
    E2=.5*(old_energy+E1+dt*(scatter(energy_flux2,mesh)+heat2))
    for k,(a,b) in enumerate([(s1,stage1_sigma),(s2,final_sigma),(E1,stage1_energy),(E2,final_energy)]):
        stage_errors[k]=max(stage_errors[k],np.max(abs(a-b))/np.max(abs(b)))
def check_j(*,old_j,stage1_j,final_j,drag_j1,drag_j2,j_flux1,j_flux2,j_source1,j_source2,dt,mesh):
    stage_count[1]+=1
    j1=old_j+drag_j1+dt*(scatter(j_flux1,mesh)+j_source1)
    j2=.5*(old_j+drag_j1+j1+dt*(scatter(j_flux2,mesh)+j_source2))+drag_j2
    stage_errors[4]=max(stage_errors[4],max(abs(j1-stage1_j))/max(1,max(abs(stage1_j))))
    stage_errors[5]=max(stage_errors[5],max(abs(j2-final_j))/max(1,max(abs(final_j))))

# Distinct members of equilibrium family; no known U/T passed to solver.
families=[]
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n)
    for U,T in [(20,210),(-8,190),(35,235),(0,210)]:
        q=equilibrium(m,P,U,T)
        rec=Reconstruction(m,True);rhs,F,H=rec.calc(q,z,P)
        # 1/4 sol for finest grid; independent long tests cover more.
        out,l=run(q,z,m,P,SOL/(4 if lv==3 else 1))
        s,u,t,_=vars(q,P,z);ss,uu,tt,_=vars(out,P,z)
        drift=float(np.sqrt(m.area@np.sum((uu-u)**2,axis=1)/m.area.sum()))
        r=dict(cells=m.n,U=U,T=T,sols=1/(4 if lv==3 else 1),wind_rms=drift,
               sigma_abs=float(max(abs(ss-s))),T_abs=float(max(abs(tt-t))),
               relative_entropy=relative_entropy(out,q,z,m,P),rhs_max=np.max(abs(rhs),axis=0).tolist(),**l)
        assert drift<1e-8 and r['sigma_abs']<1e-8 and r['T_abs']<1e-8
        families.append(r)
# Terrain is exactly original Q37 fallback, not new gradient-wind proof.
m=Mesh(2);z=6000*m.xyz[:,0]-3000*m.xyz[:,2]
q=state(170*np.exp(-P.g*z/(P.R*210)),210,m,P,z=z)
out,l=run(q,z,m,P,SOL)
terrain=dict(max_speed=float(np.max(np.linalg.norm(vars(out,P,z)[1],axis=1))),**l)
assert terrain['max_speed']<1e-9 and l['mode']=='q37_terrain_fallback'
# Small-perturbation independent linear l=1 acoustic oracle; pressure-work
# negative control remains available but not necessary to assert linear mode.
acoustic=[]
p=replace(P,rotation=0.)
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n);T0=210.;s0=636/p.g;x=m.xyz[:,0];eps=1e-5
    c2=p.gamma*p.R*T0;omega=np.sqrt(2*c2)/m.radius;seconds=.25*np.pi/omega
    grad=np.array([1.,0.,0.])-x[:,None]*m.xyz
    sex=s0*(1+eps*x*np.cos(omega*seconds));uex=-c2*eps*np.sin(omega*seconds)/(m.radius*omega)*grad
    Tex=T0*(1+(p.gamma-1)*eps*x*np.cos(omega*seconds))
    s=s0*(1+eps*x);q=state(s,T0*(s/s0)**(p.gamma-1),m,p)
    out,l=run(q,z,m,p,seconds)
    s,u,T,_=vars(out,p,z)
    acoustic.append(dict(cells=m.n,sigma_L1_normalized=float(m.area@abs(s-sex)/(m.area@abs(sex-s0))),
                         wind_L1_normalized=float(m.area@np.linalg.norm(u-uex,axis=1)/(m.area@np.linalg.norm(uex,axis=1))),
                         temperature_L1_normalized=float(m.area@abs(T-Tex)/(m.area@abs(Tex-T0))),**l))
assert acoustic[-1]['wind_L1_normalized']<acoustic[0]['wind_L1_normalized']
# Strong random fields and small non-axisymmetric perturbations. Entropy is
# challenged with NO heat/drag in this section. No premise of entropy stability.
random_rows=[]; m=Mesh(2);z=np.zeros(m.n);p=P
for i in range(24):
    s=170*np.exp(rng.uniform(-1,1,m.n));T=rng.uniform(180,250,m.n)
    u=rng.normal(0,20,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
    q=state(s,T,m,p,u);rec=Reconstruction(m,True);rhs,F,H=rec.calc(q,z,p)
    deriv=dSdt(q,rhs,z,m,p)
    out,l=run(q,z,m,p,1800,on_flux=check,on_jflux=check_j)
    change=(entropy(out,z,m,p)-entropy(q,z,m,p))/(m.area@s)
    random_rows.append(dict(i=i,dSdt_JkgK_s=deriv,deltaS_JkgK=change,**l))
assert min(r['minT'] for r in random_rows)>0 and min(r['min_sigma'] for r in random_rows)>0
assert max(stage_errors)<1e-12
perturbed=[]
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n);eq=equilibrium(m,p,20,210);s,u,T,_=vars(eq,p,z)
    x,y,zz=m.xyz.T
    for kind in ['pressure','thermal','wind']:
        eps=.01
        ss=s*(1+eps*x) if kind=='pressure' else s
        tt=T*(1+eps*x*y) if kind=='thermal' else T
        w=np.array([0.,1.,0.])-y[:,None]*m.xyz
        uu=u+eps*20*w if kind=='wind' else u
        q=state(ss,tt,m,p,uu);rec=Reconstruction(m,True);rhs,F,H=rec.calc(q,z,p)
        deriv=dSdt(q,rhs,z,m,p)
        out,l=run(q,z,m,p,3600,on_flux=check,on_jflux=check_j)
        df=relative_entropy(out,eq,z,m,p)-relative_entropy(q,eq,z,m,p)
        dS=(entropy(out,z,m,p)-entropy(q,z,m,p))/(m.area@ss)
        perturbed.append(dict(cells=m.n,kind=kind,dSdt_JkgK_s=deriv,deltaS_JkgK=dS,
                              bregman_change_JkgK=df,max_wind_response=float(np.max(np.linalg.norm(vars(out,p,z)[1]-uu,axis=1))),**l))
assert max(stage_errors)<1e-12
# Independent linear heat and drag ledger on flat rotating atmosphere.
m=Mesh(1);z=np.zeros(m.n);p=replace(P,drag=2e-5)
q=equilibrium(m,p,20,210);Q0=11*m.xyz[:,0]+4;Qd=2*m.xyz[:,1]/1800
out,l=run(q,z,m,p,1800,heat=lambda t:Q0+Qd*t,on_flux=check,on_jflux=check_j)
analytic=float(m.area@(Q0*1800+Qd*1800**2/2))
assert abs(l['heat_J']-analytic)/max(1,abs(analytic))<1e-12
assert abs(l['axial_relative_residual'])<1e-12
assert max(stage_errors)<1e-12
print(json.dumps(dict(families=families,terrain=terrain,acoustic=acoustic,
                    random=random_rows,perturbed=perturbed,stage_counts=stage_count.tolist(),
                    stage_errors=stage_errors.tolist(),heat_drag=l),indent=2))
