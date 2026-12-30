"""Sensitivity of a genuine local dissipative component; not a full entropy proof.
Do not select beta solely because it repairs one counterexample.
"""
from balanced import *
from dataclasses import replace
import json
P=Parameters()
BETAS=(0.,.025,.05,.1,.25)
def entropy_change(q,out,z,m,p):
    s,u,T,_=vars(q,p,z);ss,uu,TT,_=vars(out,p,z)
    dS=(ss-s)*(p.cp*np.log(T)-p.R*np.log(s))+ss*(p.cp*np.log1p((TT-T)/T)-p.R*np.log1p((ss-s)/s))
    return float(m.area@dS/(m.area@s))
def draw(m,rng):
    U=rng.uniform(-35,35);T=rng.uniform(185,230);q=equilibrium(m,P,U,T)
    scale=10**rng.uniform(-3,0)
    sig,u,TT,_=vars(q,P)
    a=rng.normal(size=3);v=rng.normal(size=3);c=rng.normal(size=3)
    x=m.xyz;sig2=sig*np.exp(scale*.08*(x@a));T2=TT+scale*8*(x@c)
    vec=np.cross(v,x)+np.cross(np.cross(c,x),x)
    return state(sig2,T2,m,P,u+scale*8*vec),dict(U=U,T=T,scale=scale)
def one(q,m,beta,seconds=3600):
    z=np.zeros(m.n)
    out,l=run(q,z,m,P,seconds,entropy_viscosity=beta)
    return dict(beta=beta,deltaS_JkgK=entropy_change(q,out,z,m,P),**{k:v for k,v in l.items() if k!='entropy_viscosity'})
if __name__=="__main__":
    m=Mesh(1)
    rng=np.random.default_rng(20261230)
    for i in range(9):q,case=draw(m,rng)
    counter=[one(q,m,b) for b in BETAS]
    # Independent new seed, same family distribution. No adaptive beta by state.
    rng=np.random.default_rng(20261231);held=[draw(m,rng)[0] for i in range(64)]
    heldout=[]
    for b in BETAS:
        rows=[one(q,m,b) for q in held]
        heldout.append(dict(beta=b,cases=len(rows),min_dS=min(r['deltaS_JkgK'] for r in rows),
                        max_dS=max(r['deltaS_JkgK'] for r in rows),
                        negative_indices=[i for i,r in enumerate(rows) if r['deltaS_JkgK']< -1e-10],
                        min_added_entropy=min(r['viscosity_entropy_JkgK'] for r in rows),
                        max_added_entropy=max(r['viscosity_entropy_JkgK'] for r in rows),
                        min_added_edge_rate=min(r['viscosity_min_edge_rate_JKs'] for r in rows),
                        max_conservation=max(max(abs(r[k]) for k in ('mass_relative','energy_relative_residual','axial_relative_residual')) for r in rows)))
    m=Mesh(3);s,u,T,_=vars(equilibrium(m,P,20,210),P)
    q=state(s*(1+.01*m.xyz[:,0]),T,m,P,u)
    pressure=[one(q,m,b) for b in BETAS]
    acoustic=[]
    p=replace(P,rotation=0.)
    for lv in [1,2,3]:
        m=Mesh(lv);z=np.zeros(m.n);T0=210.;s0=636/p.g;x=m.xyz[:,0];eps=1e-5
        c2=p.gamma*p.R*T0;omega=np.sqrt(2*c2)/m.radius;seconds=.25*np.pi/omega
        grad=np.array([1.,0.,0.])-x[:,None]*m.xyz
        sex=s0*(1+eps*x*np.cos(omega*seconds));uex=-c2*eps*np.sin(omega*seconds)/(m.radius*omega)*grad
        Tex=T0*(1+(p.gamma-1)*eps*x*np.cos(omega*seconds))
        s=s0*(1+eps*x);q=state(s,T0*(s/s0)**(p.gamma-1),m,p)
        for b in (0.,.05,.25):
            out,l=run(q,z,m,p,seconds,entropy_viscosity=b)
            s,u,T,_=vars(out,p,z)
            acoustic.append(dict(cells=m.n,beta=b,sigma_L1_normalized=float(m.area@abs(s-sex)/(m.area@abs(sex-s0))),
                             wind_L1_normalized=float(m.area@np.linalg.norm(u-uex,axis=1)/(m.area@np.linalg.norm(uex,axis=1))),
                             temperature_L1_normalized=float(m.area@abs(T-Tex)/(m.area@abs(Tex-T0))),**l))
    print(json.dumps(dict(counter_parameters=case,counter=counter,heldout=heldout,
                          pressure_1280=pressure,acoustic=acoustic),indent=2))
