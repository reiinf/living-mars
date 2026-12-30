"""Independent bounded conservative antidiffusive limiter recipe.
Actual low-order anchor and flux supplied by caller. Not Q54 production code.
Conservative z=(d,v,i,l,J,K,E0), canonical E0=E-href*W, K=north momentum.
"""
from pathlib import Path
import importlib.util,sys
from dataclasses import replace
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);obj=importlib.util.module_from_spec(spec);sys.modules[name]=obj;spec.loader.exec_module(obj);return obj
th=module('q54_qa_q45_thermo',ROOT/'Q-45'/'thermo'/'thermo.py')
q49=module('q54_qa_q49_sphere',ROOT/'Q-49'/'sphere'/'core.py')
def scatter(l,r,x,n):
    out=np.zeros((n,x.shape[1]),dtype=x.dtype)
    np.add.at(out,l,-x);np.add.at(out,r,x);return out
def outgoing(l,r,F,n):
    out=np.zeros((n,F.shape[1]),dtype=F.dtype)
    np.add.at(out,l,np.maximum(F,0));np.add.at(out,r,np.maximum(-F,0));return out
def frame(m):
    xyz=m.xyz;en=np.cross(np.array([0.,0.,1.]),xyz);c=np.linalg.norm(en,axis=1);east=en/c[:,None];north=np.cross(xyz,east)
    return c,east,north
def encode(q,m,p):
    q=np.asarray(q,float);s=q[:,0];w=q[:,5];v=q[:,6];l=q[:,7];i=(w-v)-l;d=s-w
    c,east,north=frame(m);J=m.radius*c*(np.sum(q[:,1:4]*east,axis=1)+p.rotation*m.radius*c*s)
    K=np.sum(q[:,1:4]*north,axis=1);E0=q[:,4]-p.href*w
    return np.column_stack((d,v,i,l,J,K,E0))
def decode(z,m,p):
    d,v,i,l,J,K,E0=np.asarray(z,float).T;w=v+i+l;s=d+w
    c,east,north=frame(m);me=J/(m.radius*c)-p.rotation*m.radius*c*s
    momentum=me[:,None]*east+K[:,None]*north
    return np.column_stack((s,momentum,E0+p.href*w,w,v,l))
def bracket_valid(z,m,p):
    """Test full finite phase enthalpy bracket on actual candidate state.
    No assumption upper/lower bracket sets are convex in all conserved coords.
    """
    z=np.asarray(z,float);n=m.n;good=np.all(np.isfinite(z),axis=1)&(z[:,0]>0)&np.all(z[:,1:4]>=0,axis=1)
    if not good.any():return good
    d,v,i,l,J,K,E0=z[good].T;w=v+i+l;s=d+w
    c,_,_=frame(m);c=c[good];me=J/(m.radius*c)-p.rotation*m.radius*c*s
    HH=E0-(me*me+K*K)/(2*s);p0=replace(p,href=0.)
    def endpoint(T,kind):
        vv=th.sat_v(np.full_like(s,T),s,w,p0,kind)
        return p.cp*d*T+vv*th.phase_enthalpy(T,'vapour',p0)+(w-vv)*th.phase_enthalpy(T,kind,p0)
    Hlo=endpoint(p.Tmin,'ice');Hhi=endpoint(p.Tmax,'liquid')
    # Boundary tolerance only for existing float-represented thermal states.
    tol=32*np.finfo(float).eps*np.maximum(1,np.maximum(abs(Hlo),abs(Hhi)))
    good[good]=np.isfinite(HH)&(HH>=Hlo-tol)&(HH<=Hhi+tol)
    return good
def low_anchor(q,m,p,dt):
    """Actual Q49 low-order accepted Euler anchor. z species use actual
    independently transported fluxes, not dependent I subtraction."""
    low=q49.Reconstruction(m);rhs,F,_=low.calc(q,p);z=encode(q,m,p)
    lowsp=F[:,[5,3,6,7]]
    old=z[:,:4];assert np.min(old)>=0
    zlo=encode(q+dt*rhs,m,p)
    zlo[:,:4]=old+dt*scatter(m.l,m.r,lowsp,m.n)/m.area[:,None]
    return z,zlo,F

def limit(old,anchor,lowsp,df,m,p,dt,max_local_rounds=24):
    """One common edge factor for every z column. Bounds actual gross
    outflow against OLD stocks, not merely post-update positivity.
    Local enthalpy backtracking is a candidate filter, not convexity proof.
    """
    old=np.asarray(old,float);anchor=np.asarray(anchor,float);df=np.asarray(df,float)
    if old.shape!=(m.n,7) or anchor.shape!=old.shape or df.shape!=(len(m.l),7) or lowsp.shape!=(len(m.l),4) or dt<=0 or not np.all(np.isfinite(df)):raise ValueError('bad limiter inputs')
    if not np.all(bracket_valid(anchor,m,p)):raise ValueError('low anchor not admissible')
    q49.quantities(q49.phase(decode(anchor,m,p),p),p)
    stock=old[:,:4];loout=outgoing(m.l,m.r,lowsp,m.n);budget=stock*m.area[:,None]/dt
    if np.any(stock<0) or np.any((stock==0)&(loout>0)) or np.any(loout>budget*(1+32*np.finfo(float).eps)):
        raise ValueError('low anchor gross donor invalid')
    remaining=budget-loout
    # Roundoff here only changes a correction coefficient, never stocks.
    remaining=np.maximum(0.,remaining)*(1-64*np.finfo(float).eps)
    extra=outgoing(m.l,m.r,df[:,:4],m.n)
    r=np.divide(remaining,extra,out=np.ones_like(remaining),where=extra>0)
    r=np.minimum(1,np.maximum(0,r))
    # δ>0 can add outgoing from left; δ<0 from right. One common theta.
    edge=np.ones(len(m.l))
    for k in range(4):
        dk=df[:,k];edge=np.minimum(edge,np.where(dk>0,r[m.l,k],np.where(dk<0,r[m.r,k],1.)))
    theta=edge.copy()
    def trial():return anchor+dt*scatter(m.l,m.r,theta[:,None]*df,m.n)/m.area[:,None]
    rounds=0;fallback=0
    def valid(z):
        good=bracket_valid(z,m,p)
        # Actual production phase/decoder must also accept the candidate.
        ids=np.flatnonzero(good);raw=decode(z,m,p)
        def check(ix):
            if not len(ix):return
            try:q49.quantities(q49.phase(raw[ix],p),p)
            except ValueError:
                if len(ix)==1:good[ix]=False
                else:
                    mid=len(ix)//2;check(ix[:mid]);check(ix[mid:])
        check(ids);return good
    z=trial();bad=~valid(z)
    while np.any(bad):
        touching=bad[m.l]|bad[m.r]
        if not np.any(theta[touching]>0):raise RuntimeError('invalid state despite low anchor')
        if rounds<max_local_rounds:theta[touching]*=.5
        else:
            # Remove accepted correction on invalid cell's incident faces;
            # neighbors rechecked, finite monotone elimination of faces.
            theta[touching]=0.;fallback+=1
        z=trial();bad=~valid(z);rounds+=1
        if fallback>len(theta):raise RuntimeError('bounded local fallback exhausted')
    out=outgoing(m.l,m.r,lowsp+theta[:,None]*df[:,:4],m.n)
    if np.any((stock==0)&(out>0)) or np.any(out>budget*(1+64*np.finfo(float).eps)):raise AssertionError('gross donor proof failed numerically')
    residual=np.sum(np.asarray(m.area,np.longdouble)[:,None]*(np.asarray(z,np.longdouble)-np.asarray(anchor,np.longdouble)),axis=0)
    scale=np.sum(np.asarray(m.area,np.longdouble)[:,None]*(np.abs(np.asarray(z,np.longdouble))+np.abs(np.asarray(anchor,np.longdouble))),axis=0)
    return z,theta,dict(theta_mass_min=float(edge.min()),theta_mass_mean=float(edge.mean()),theta_final_min=float(theta.min()),theta_final_mean=float(theta.mean()),local_rounds=rounds,fallback_rounds=fallback,
      max_correction_global_relative=float(np.max(abs(residual)/np.maximum(1,scale))),max_gross_fraction=float(np.max(np.divide(out,budget,out=np.zeros_like(out),where=budget>0))),min_species=float(z[:,:4].min()))
