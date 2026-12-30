"""One fixed mesh-scaled coefficient, not adaptively chosen from entropy outcome."""
from viscosity import draw,entropy_change
from balanced import *
from dataclasses import replace
import json
P=Parameters()
def beta(m):
    # O(h/R) coefficient, so added LLF-like dissipation of smooth data
    # is formally O(h²), rather than a fixed first-order term.
    return .05*float(max(m.length))/m.radius
rng=np.random.default_rng(20270101)
tests=[]
for lv,count in [(1,24),(2,16),(3,6)]:
    m=Mesh(lv);z=np.zeros(m.n);b=beta(m)
    states=[draw(m,rng)[0] for _ in range(count)]
    ds=[];dsv=[]
    for q in states:
        for B,store in [(0.,ds),(b,dsv)]:
            out,l=run(q,z,m,P,3600,entropy_viscosity=B)
            store.append(entropy_change(q,out,z,m,P))
    tests.append(dict(cells=m.n,beta=b,cases=count,min_default=min(ds),min_scaled=min(dsv),
                      default_negative=[i for i,x in enumerate(ds) if x< -1e-10],
                      scaled_negative=[i for i,x in enumerate(dsv) if x< -1e-10]))
# Previously discovered 1280 pressure and 80 ensemble counterexamples.
controls=[]
m=Mesh(1);rng=np.random.default_rng(20261230)
for i in range(9):q,case=draw(m,rng)
out,l=run(q,np.zeros(m.n),m,P,3600,entropy_viscosity=beta(m))
controls.append(dict(cells=m.n,beta=beta(m),deltaS=entropy_change(q,out,np.zeros(m.n),m,P)))
m=Mesh(3);s,u,T,_=vars(equilibrium(m,P,20,210),P);q=state(s*(1+.01*m.xyz[:,0]),T,m,P,u)
out,l=run(q,np.zeros(m.n),m,P,3600,entropy_viscosity=beta(m))
controls.append(dict(cells=m.n,beta=beta(m),deltaS=entropy_change(q,out,np.zeros(m.n),m,P)))
# Acoustic refinement and exact equilibrium response with scaled viscosity.
acoustic=[];p=replace(P,rotation=0.)
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n);T0=210.;s0=636/p.g;x=m.xyz[:,0];eps=1e-5
    c2=p.gamma*p.R*T0;omega=np.sqrt(2*c2)/m.radius;seconds=.25*np.pi/omega
    grad=np.array([1.,0.,0.])-x[:,None]*m.xyz
    sex=s0*(1+eps*x*np.cos(omega*seconds));uex=-c2*eps*np.sin(omega*seconds)/(m.radius*omega)*grad
    Tex=T0*(1+(p.gamma-1)*eps*x*np.cos(omega*seconds))
    s=s0*(1+eps*x);q=state(s,T0*(s/s0)**(p.gamma-1),m,p)
    out,l=run(q,z,m,p,seconds,entropy_viscosity=beta(m));s,u,T,_=vars(out,p,z)
    q0=equilibrium(m,P,20,210);o,_=run(q0,z,m,P,3600,entropy_viscosity=beta(m))
    acoustic.append(dict(cells=m.n,beta=beta(m),sigma_L1_normalized=float(m.area@abs(s-sex)/(m.area@abs(sex-s0))),
                         wind_L1_normalized=float(m.area@np.linalg.norm(u-uex,axis=1)/(m.area@np.linalg.norm(uex,axis=1))),
                         temperature_L1_normalized=float(m.area@abs(T-Tex)/(m.area@abs(Tex-T0))),
                         eq_wind_max_delta=float(np.max(np.linalg.norm(vars(o,P,z)[1]-vars(q0,P,z)[1],axis=1))),**l))
print(json.dumps(dict(heldout=tests,controls=controls,acoustic=acoustic),indent=2))
