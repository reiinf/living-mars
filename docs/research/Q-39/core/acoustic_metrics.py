"""Reissue acoustic comparisons on final source with non-cancelling J scale."""
from balanced import *
from dataclasses import replace
import json
p=Parameters(rotation=0.)
rows=[]
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n);T0=210.;s0=636/p.g;x=m.xyz[:,0];eps=1e-5
    c2=p.gamma*p.R*T0;omega=np.sqrt(2*c2)/m.radius;seconds=.25*np.pi/omega
    grad=np.array([1.,0.,0.])-x[:,None]*m.xyz
    sex=s0*(1+eps*x*np.cos(omega*seconds));uex=-c2*eps*np.sin(omega*seconds)/(m.radius*omega)*grad
    Tex=T0*(1+(p.gamma-1)*eps*x*np.cos(omega*seconds))
    s=s0*(1+eps*x);q=state(s,T0*(s/s0)**(p.gamma-1),m,p)
    for name,b in [('pure',0.),('fixed_005',.05),('fixed_025',.25),('mesh_scaled',.05*max(m.length)/m.radius)]:
        out,l=run(q,z,m,p,seconds,entropy_viscosity=b)
        s,u,T,_=vars(out,p,z)
        rows.append(dict(cells=m.n,variant=name,beta=b,sigma_L1_normalized=float(m.area@abs(s-sex)/(m.area@abs(sex-s0))),
                         wind_L1_normalized=float(m.area@np.linalg.norm(u-uex,axis=1)/(m.area@np.linalg.norm(uex,axis=1))),
                         temperature_L1_normalized=float(m.area@abs(T-Tex)/(m.area@abs(Tex-T0))),**l))
    # No-pressure-work negative control; only pure scheme.
    out,l=run(q,z,m,p,seconds,work=False)
    s,u,T,_=vars(out,p,z)
    rows.append(dict(cells=m.n,variant='no_pressure_work',beta=0.,
                     sigma_L1_normalized=float(m.area@abs(s-sex)/(m.area@abs(sex-s0))),
                     wind_L1_normalized=float(m.area@np.linalg.norm(u-uex,axis=1)/(m.area@np.linalg.norm(uex,axis=1))),
                     temperature_L1_normalized=float(m.area@abs(T-Tex)/(m.area@abs(Tex-T0))),**l))
print(json.dumps(rows,indent=2))
