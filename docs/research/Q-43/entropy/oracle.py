"""Independent frozen-column and base-pressure entropy diagnostics.
Uses longdouble to reduce cancellation. No model changes, no phase proof.
"""
import numpy as np
LD=np.longdouble

def xlog(x,y):
    # x log y; define zero contribution at x=0 including y=0.
    x,y=np.broadcast_arrays(np.asarray(x,dtype=LD),np.asarray(y,dtype=LD))
    if np.any(x<0) or np.any((x>0)&(y<=0)): raise ValueError('invalid logarithm')
    out=np.zeros_like(x); sel=x>0
    out[sel]=x[sel]*np.log(y[sel]); return out

def primitives(q,p):
    q=np.asarray(q,dtype=LD)
    s=q[...,0];w=q[...,5];v=q[...,6];d=s-w;i=w-v
    if np.any(d<=0) or np.any(v<0) or np.any(i<0): raise ValueError('mass')
    u=q[...,1:4]/s[...,None]
    C=LD(p.cp)*d+LD(p.cpv)*v+LD(p.ci)*i
    rd=LD(p.R)*d;rv=LD(p.Rv)*v;R=rd+rv
    h=q[...,4]-s*np.sum(u*u,axis=-1)/2-LD(p.Lv0)*v-LD(p.href)*w
    T=h/C
    if np.any(T<=0): raise ValueError('T')
    return s,u,d,v,i,C,rd,rv,R,h,T

def entropy_area(q,p):
    s,u,d,v,i,C,rd,rv,R,h,T=primitives(q,p)
    # References: Tref K and 1 kg/m² for each species.
    return C*np.log(T/LD(p.tref))-xlog(rd,d)-xlog(rv,v)

def gradient_area(q,p):
    """Gradient wrt (sigma,mxyz,E,w,v), interior of H2O-vapour domain.
    Ice can be exactly zero: no ice-density entropy term."""
    s,u,d,v,i,C,rd,rv,R,h,T=primitives(q,p)
    if np.any(v<=0): raise ValueError('vapour zero: use continuous entropy values, not finite gradient')
    k=np.sum(u*u,axis=-1)/2; b=np.log(T/LD(p.tref))-1
    gd=LD(p.cp)*b+k/T-LD(p.R)*(np.log(d)+1)
    gi=LD(p.ci)*b+(k-LD(p.href))/T
    gv=LD(p.cpv)*b+(k-LD(p.href)-LD(p.Lv0))/T-LD(p.Rv)*(np.log(v)+1)
    return np.concatenate([gd[...,None],-u/T[...,None],(1/T)[...,None],(gi-gd)[...,None],(gv-gi)[...,None]],axis=-1)

def empirical_psat(T):
    T=np.asarray(T,dtype=LD)
    return np.exp(LD('9.550426')-LD('5723.265')/T+LD('3.53068')*np.log(T)-LD('.00728332')*T)

def compatible_psat(T,p):
    T=np.asarray(T,dtype=LD);tr=LD(p.tref)
    return empirical_psat(tr)*np.exp(((LD(p.cpv)-LD(p.ci))*np.log(T/tr)+LD(p.Lv0)*(1/tr-1/T))/LD(p.Rv))

def entropy_pressure(q,p):
    s,u,d,v,i,C,rd,rv,R,h,T=primitives(q,p)
    pb=LD(p.g)*s;pd=pb*rd/R;pv=pb*rv/R;pref=empirical_psat(LD(p.tref))
    return C*np.log(T/LD(p.tref))-xlog(rd,pd/pref)-xlog(rv,pv/pref)+LD(p.Ls)/LD(p.tref)*v

def pressure_phase_derivative(q,p):
    s,u,d,v,i,C,rd,rv,R,h,T=primitives(q,p)
    if np.any(v<=0):raise ValueError('vapour zero')
    return LD(p.Rv)*np.log(compatible_psat(T,p)/(LD(p.g)*s*rv/R))

def weighted_delta(old,new,m,p,fun=entropy_area):
    a=np.asarray(m.area,dtype=LD)
    return float(np.sum(a*(fun(new,p)-fun(old,p)))/np.sum(a*np.asarray(old[:,0],dtype=LD)))

def logmean(a,b):
    a,b=LD(a),LD(b)
    if a<0 or b<0:raise ValueError('negative logmean arguments')
    if a==0 or b==0:return LD(0)
    if a==b:return a
    z=(b-a)/a
    return (b-a)/np.log1p(z) if abs(z)<LD('.5') else (b-a)/(np.log(b)-np.log(a))

def planar_ec(a,b,p,n):
    """Exact frozen interior EC pair in q coordinates; no sphere metric proof."""
    sa,ua,da,va,ia,Ca,rda,rva,Ra,ha,Ta=primitives(a,p)
    sb,ub,db,vb,ib,Cb,rdb,rvb,Rb,hb,Tb=primitives(b,p)
    n=np.asarray(n,dtype=LD);u=(ua+ub)/2;un=u@n
    betaa=1/Ta;betab=1/Tb;betalog=logmean(betaa,betab)
    fd=logmean(da,db)*un;fv=logmean(va,vb)*un;fi=(ia+ib)/2*un;fs=fd+fv+fi
    pp=(Ra+Rb)/(betaa+betab)
    fm=fs*u+pp*n
    fe=(LD(p.cp)/betalog)*fd+(LD(p.cpv)/betalog+LD(p.Lv0)+LD(p.href))*fv+(LD(p.ci)/betalog+LD(p.href))*fi+fs*(ua@ub)/2+pp*un
    return np.r_[fs,fm,fe,fv+fi,fv]

def entropy_potential(q,p,n):
    s,u,d,v,i,C,rd,rv,R,h,T=primitives(q,p)
    return R*(u@np.asarray(n,dtype=LD))
