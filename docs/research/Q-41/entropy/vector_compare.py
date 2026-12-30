"""Reproduce selected inputs of scalar verification with the vector high-order variant.
Same entropy source/limiter/anchor; not a new selected production solver.
"""
from vector_core import *
from dataclasses import replace
import json,time
P=Parameters();rng=np.random.default_rng(20270102)
def ds(q,out,z,m,p):
    s,u,T,_=vars(q,p,z);ss,uu,TT,_=vars(out,p,z)
    d=(ss-s)*(p.cp*np.log(T)-p.R*np.log(s))+ss*(p.cp*np.log1p((TT-T)/T)-p.R*np.log1p((ss-s)/s))
    return float(m.area@d/(m.area@s))
def direct(q,rhs,z,m,p):
    s,u,T,_=vars(q,p,z);v=np.column_stack((p.cp*np.log(T)-p.R*np.log(s)-p.cp-p.R+(.5*np.sum(u*u,axis=1)-p.g*z)/T,-u/T[:,None],1/T))
    return float(np.sum(m.area.astype(np.longdouble)*np.sum(v.astype(np.longdouble)*rhs.astype(np.longdouble),axis=1)))
def test(q,m,kind,i):
    z=np.zeros(m.n);op=Operator(m);rhs,F,H=op.calc(q,z,P)
    d=op.last.copy();d['direct_relative']=(direct(q,rhs,z,m,P)-d['pair_entropy_rate'])/max(d['entropy_scale'],1.)
    assert abs(d['direct_relative'])<5e-13
    out,l=run(q,z,m,P,1800 if kind=='strong' else 3600)
    return dict(cells=m.n,kind=kind,i=i,deltaS=ds(q,out,z,m,P),instant=d,**l)
rows=[]
# Generate all original cases to keep identical PRNG sequence; predetermined
# subset first 4 strong per grid and first 3 smooth per grid.
for lv,num in [(1,12),(2,6)]:
    m=Mesh(lv)
    for i in range(num):
        s=170*np.exp(rng.uniform(-1.5,1.5,m.n));T=rng.uniform(140,310,m.n)
        u=rng.normal(0,35,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
        if i<4:rows.append(test(state(s,T,m,P,u),m,'strong',i))
for lv,num in [(1,16),(2,10),(3,4)]:
    m=Mesh(lv)
    for i in range(num):
        U=rng.uniform(-40,40);T=rng.uniform(180,240);q=equilibrium(m,P,U,T)
        scale=10**rng.uniform(-3,0);s,u,TT,_=vars(q,P)
        a=rng.normal(size=3);v=rng.normal(size=3);c=rng.normal(size=3);x=m.xyz
        s2=s*np.exp(scale*.08*(x@a));T2=TT+scale*8*(x@c)
        vec=np.cross(v,x)+np.cross(np.cross(c,x),x)
        if i<3:rows.append(test(state(s2,T2,m,P,u+scale*8*vec),m,'smooth',i))
families=[]
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n)
    for U,T in [(20,210),(-8,190),(35,235),(0,210)]:
        q=equilibrium(m,P,U,T);out,l=run(q,z,m,P,3600)
        u=vars(q,P,z)[1];uu=vars(out,P,z)[1]
        wind=float(np.sqrt(m.area@np.sum((uu-u)**2,axis=1)/m.area.sum()))
        assert wind<1e-8
        families.append(dict(cells=m.n,U=U,T=T,wind_rms=wind,**l))
acoustic=[];p=replace(P,rotation=0.)
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n);x=m.xyz[:,0];s0=636/p.g;T0=210.;ep=1e-5
    c2=p.gamma*p.R*T0;omega=np.sqrt(2*c2)/m.radius;seconds=.25*np.pi/omega
    grad=np.array([1.,0.,0.])-x[:,None]*m.xyz
    sex=s0*(1+ep*x*np.cos(omega*seconds));uex=-c2*ep*np.sin(omega*seconds)/(m.radius*omega)*grad
    Tex=T0*(1+(p.gamma-1)*ep*x*np.cos(omega*seconds));s=s0*(1+ep*x)
    q=state(s,T0*(s/s0)**(p.gamma-1),m,p);t=time.process_time()
    out,l=run(q,z,m,p,seconds);ss,u,TT,_=vars(out,p,z)
    acoustic.append(dict(cells=m.n,cpu_s=time.process_time()-t,
      sigma_L1=float(m.area@abs(ss-sex)/(m.area@abs(sex-s0))),wind_L1=float(m.area@np.linalg.norm(u-uex,axis=1)/(m.area@np.linalg.norm(uex,axis=1))),
      temperature_L1=float(m.area@abs(TT-Tex)/(m.area@abs(Tex-T0))),**l))
print(json.dumps(dict(subset=rows,families=families,acoustic=acoustic),indent=2))
