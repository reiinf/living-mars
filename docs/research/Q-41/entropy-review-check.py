"""Independent Q41 entropy audit; actual operators, own entropy/face algebra.
Synthetic held-out controls only; no claims of fully discrete theorem.
"""
from pathlib import Path
import sys,importlib.util,json,math,hashlib
import numpy as np
from dataclasses import replace
root=Path(__file__).resolve().parent/'entropy'
def load(name,path):
    sp=importlib.util.spec_from_file_location(name,path);obj=importlib.util.module_from_spec(sp);sys.modules[name]=obj;sp.loader.exec_module(obj);return obj
base=load('qa_q41_entropy_scalar',root/'entropy_core.py')
vector=load('qa_q41_entropy_vector',root/'vector_core.py') if (root/'vector_core.py').exists() else None
ld=np.longdouble

def dry_vars(q,p,z):
    q=np.asarray(q,dtype=ld);s=q[:,0];u=q[:,1:4]/s[:,None]
    T=(q[:,4]/s-np.sum(u*u,axis=1)/2-ld(p.g)*z)/ld(p.cp)
    return s,u,T

def rate(q,rhs,m,p,z):
    s,u,T=dry_vars(q,p,z);w0=ld(p.cp)*np.log(T)-ld(p.R)*np.log(s)-ld(p.cp)-ld(p.R)+(np.sum(u*u,axis=1)/2-ld(p.g)*z)/T
    w=np.column_stack((w0,-u/T[:,None],1/T));return float(np.sum(m.area.astype(ld)*np.sum(w*rhs.astype(ld),axis=1)))

def dS(q,r,m,p,z):
    s,u,T=dry_vars(q,p,z);b,v,TT=dry_vars(r,p,z)
    delta=(b-s)*(ld(p.cp)*np.log(T)-ld(p.R)*np.log(s))+b*(ld(p.cp)*np.log1p((TT-T)/T)-ld(p.R)*np.log1p((b-s)/s))
    return float(np.sum(m.area.astype(ld)*delta)/np.sum(m.area.astype(ld)*s))


def face_check(op,q,m,p,z):
    # derive the entropy gradient in the original tangent variables and
    # transform to (sigma,j,k,E) AT CELL and quadrature point independently.
    s,u,T,_=base.vars(q,p,np.full(m.n,z));c=np.linalg.norm(np.cross([0.,0.,1.],m.xyz),axis=1)
    east=np.cross([0.,0.,1.],m.xyz)/c[:,None];north=np.cross(m.xyz,east)
    ue=np.sum(u*east,axis=1);V=np.sum(u*north,axis=1);U=ue/c;A=(.5*U*U+p.rotation*m.radius*U)/(p.R*T)
    def entropy_grad(s,T,ue,V,c):
        Wsigma=p.cp*np.log(T)-p.R*np.log(s)-p.cp-p.R+(.5*(ue*ue+V*V)-p.g*z)/T
        # j fixed => derivative of m_e w.r.t. sigma = -Omega R c
        Wsigma+=p.rotation*m.radius*c*ue/T
        return np.stack((Wsigma,-ue/(m.radius*c*T),-V/T,1/T),axis=-1)
    cell=entropy_grad(s,T,ue,V,c)
    L=op._reference(s,T,U,V,A,c*c,m.l);R=op._reference(s,T,U,V,A,c*c,m.r)
    checks=[]
    for X,idx in ((L,m.l),(R,m.r)):
        a,t,Uf,Vf=X;facew=entropy_grad(a,t,Uf*op.qc,Vf,op.qc)
        checks.append(float(np.max(abs(facew-cell[idx,None,:])/np.maximum(1.,abs(facew)))))
    # Actual raw integrated EC+D, independent entropy potential wF-Su = -Rg*s*u_n
    C,D,_=op._ec(L,R,p,z);dw=cell[m.r]-cell[m.l]
    def potential(X):
        a,t,Uf,Vf=X
        return np.sum(-p.R*a*(Uf*op.qc*op.qne+Vf*op.qnn)*op.qlen,axis=1)
    pl,pr=potential(L),potential(R);want=pr-pl;got=np.sum(dw*C,axis=1)
    scale=np.maximum(1.,abs(pl)+abs(pr)+np.sum(abs(dw*C),axis=1)+p.R*.5*(s[m.l]+s[m.r])*m.length*np.sqrt(p.gamma*p.R*.5*(T[m.l]+T[m.r])))
    diss=np.sum(dw*D,axis=1)
    return dict(map_relative=max(checks),raw_EC_identity_relative=float(np.max(abs(got-want)/scale)),raw_dissipation_min_scaled=float(np.min(diss/(scale+np.sum(abs(dw*D),axis=1)))))


def check_case(mod,name,q,m,p,z,seconds,high=True,limited=True):
    za=np.full(m.n,z);op=mod.Operator(m,high,8)
    try:
        fc=face_check(op,q,m,p,z);rhs,_,_=op.calc(q,za,p,limited)
        d=op.last.copy();direct=rate(q,rhs,m,p,z)
        d.update(direct_longdouble_rate=direct,direct_pair_error_scaled=(direct-d['pair_entropy_rate'])/max(1.,d['entropy_scale']))
        full=[]
        def step(old,stage1,final,diagnostics1,diagnostics2,dt,mesh):full.append(dS(old,final,m,p,z))
        out,l=mod.run(q,za,m,p,seconds,limited,high_order=high,on_entropy=step)
        S=dS(q,out,m,p,z);s,u,T=dry_vars(q,p,z);ss,uu,TT=dry_vars(out,p,z)
        wind=float(np.sqrt(m.area@np.sum((uu-u)**2,axis=1)/m.area.sum()))
        return dict(case=name,cells=m.n,high=high,limited=limited,seconds=seconds,face=fc,instant=d,deltaS_J_kgK=S,step_min=min(full,default=0.),step_neg_under_1e10=sum(x< -1e-10 for x in full),
            max_sigma_rel=float(np.max(abs(ss-s)/s)),wind_rms_change=wind,max_T_abs=float(np.max(abs(TT-T))),ledger=l)
    except (ValueError,RuntimeError,FloatingPointError) as e:
        return dict(case=name,cells=m.n,high=high,limited=limited,seconds=seconds,rejected=str(e))

rows=[];rng=np.random.default_rng(20270419)
for title,mod in [('scalar',base),('vector',vector)]:
    if mod is None:continue
    m=mod.Mesh(2);p=mod.Parameters(rotation=-7.088e-5,cfl=.45);z=1375.
    q=mod.equilibrium(m,p,-23,245,z=z)
    rows.append(dict(variant=title,**check_case(mod,'stationary_reversed_z',q,m,p,z,3600.)))
    # Holdout near-zero rate: independently perturbed equilibrium, not previous seed.
    m=mod.Mesh(1);p=mod.Parameters(cfl=.45);z=0.
    q=mod.equilibrium(m,p,31,217);s,u,T,_=mod.vars(q,p);x=m.xyz;eps=1e-8
    q=mod.state(s*(1+eps*np.sin(2*x[:,0]+x[:,2])),T+eps*(x[:,1]-2*x[:,2]),m,p,u+eps*(np.cross([-.2,.7,-.5],x)))
    rows.append(dict(variant=title,**check_case(mod,'tiny_equilibrium_perturbation',q,m,p,z,1800.)))
    # Strong independent physically positive (not a Mars measurement) sharp front.
    m=mod.Mesh(1);p=mod.Parameters(cfl=.45);x=m.xyz;z=0.
    s=np.where(x[:,0]+.1*x[:,2]>0,40.,450.);T=np.where(x[:,1]>0,145.,330.)
    v=np.cross([.7,-.3,.45],x)*120.;v+=np.cross(np.cross([.23,.54,-.22],x),x)*75.
    q=mod.state(s,T,m,p,v)
    for high in (False,True):rows.append(dict(variant=title,**check_case(mod,'sharp_front',q,m,p,z,900.,high)))
    # Near vacuum and extreme ratio: bounded challenge, rejection is allowed
    # and explicitly reported, not evidence that arbitrary states are covered.
    s=np.where(x[:,0]>0,1e-7,200.);T=np.where(x[:,1]>0,100.,380.);u=np.cross([.3,.6,-.4],x)*150.
    q=mod.state(s,T,m,p,u)
    rows.append(dict(variant=title,**check_case(mod,'near_vacuum',q,m,p,z,60.,True)))
    # Strong non-equilibrium pressure/thermal smooth pattern, optional unlimited
    # reconstruction challenge separate from default limited method.
    s=170*np.exp(1.4*x[:,0]-.6*x[:,1]);T=200+65*x[:,2]+30*x[:,0]
    u=np.cross([.3,-.4,.7],x)*70.+np.cross(np.cross([.6,.2,-.3],x),x)*30.
    q=mod.state(s,T,m,p,u)
    rows.append(dict(variant=title,**check_case(mod,'unlimited_smooth',q,m,p,z,900.,True,False)))
print(json.dumps(dict(source_sha256={f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in ('entropy_core.py','vector_core.py') if (root/f).exists()},cases=rows),indent=2))
