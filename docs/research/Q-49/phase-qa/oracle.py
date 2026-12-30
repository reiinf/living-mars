"""Independent vector equilibrium oracle across the complete stable 155–310 K domain.
Q45 caloric functions are the agreed physical closure, but inversion/classification
and entropy evaluation are independent of Q49 production solver.
"""
from pathlib import Path
import importlib.util,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);obj=importlib.util.module_from_spec(spec);sys.modules[name]=obj;spec.loader.exec_module(obj);return obj
th=module('q49_phase_qa_q45',ROOT/'Q-45'/'thermo'/'thermo.py')
LD=np.longdouble
def water_sat(T,s,w,p,kind):
    """Finite all-vapour rule if p_v saturation cannot be reached."""
    T,s,w=np.broadcast_arrays(np.asarray(T,LD),np.asarray(s,LD),np.asarray(w,LD))
    e=np.exp(th.logp(T,kind));pbase=LD(p.g)*s;d=s-w
    # Compare all-vapour p_v first; avoids singular tiny saturation denominator.
    rvmax=p.Rv*w;pvmax=pbase*rvmax/(p.R*d+rvmax)
    finite=(w>0)&(pvmax>e)
    out=w.copy()
    if np.any(finite):
        den=pbase[finite]-e[finite]
        if np.any(den<=0):raise ArithmeticError('finite saturated branch has nonpositive denominator')
        out[finite]=(LD(p.R)/LD(p.Rv))*(d[finite]*e[finite]/den)
    return out

def hmix(T,s,w,v,i,l,p):
    T,s,w,v,i,l=np.broadcast_arrays(*[np.asarray(z,LD) for z in (T,s,w,v,i,l)])
    d=s-w;H=LD(p.cp)*d*T+v*th.phase_enthalpy(T,'vapour',p)
    for c,k in [(i,'ice'),(l,'liquid')]:
        m=c>0
        if np.any(m):H[m]+=c[m]*th.phase_enthalpy(T[m],k,p)
    return H

def equilibrium(s,w,H,p):
    """Vector (T,v,i,l) equilibrium at given column H excluding kinetic.
    All arrays retain longdouble. Endpoints tolerate input-roundoff only; no
    species floor, extra latent heat or pressure imposed. H is never modified.
    """
    s,w,H=np.broadcast_arrays(np.asarray(s,LD),np.asarray(w,LD),np.asarray(H,LD))
    shape=s.shape;s=s.reshape(-1);w=w.reshape(-1);H=H.reshape(-1)
    if np.any(~np.isfinite(s)) or np.any(~np.isfinite(w)) or np.any(~np.isfinite(H)) or np.any((w<0)|(s<=w)):
        raise ValueError('invalid finite total stock')
    if not th.MIN<=p.Tmin<th.TM<p.Tmax<=th.MAX:raise ValueError('full equilibrium domain required')
    d=s-w;Tm=LD(th.TM)
    def candidate(T,ss,ww,kind):
        vv=water_sat(T,ss,ww,p,kind)
        hh=LD(p.cp)*(ss-ww)*T+vv*th.phase_enthalpy(T,'vapour',p)+(ww-vv)*th.phase_enthalpy(T,kind,p)
        return hh,vv
    lo=np.full(H.shape,p.Tmin,LD);hi=np.full(H.shape,p.Tmax,LD);tm=np.full(H.shape,Tm,LD)
    Hlo,_=candidate(lo,s,w,'ice');Hhi,_=candidate(hi,s,w,'liquid')
    # Tolerance tied to stored float input E arithmetic and common water gauge.
    tol=LD(16)*np.finfo(float).eps*np.maximum(1,np.maximum(abs(H),np.maximum(abs(Hlo),abs(Hhi))))
    if np.any((H<Hlo-tol)|(H>Hhi+tol)):raise ValueError('equilibrium enthalpy outside 155–310K bracket')
    Hi,vi=candidate(tm,s,w,'ice');Hl,vl=candidate(tm,s,w,'liquid')
    if np.max(abs(vi-vl))>LD(2e-12)*max(1,np.max(w)):raise ArithmeticError('inconsistent triple saturation')
    T=np.empty_like(H);v=np.empty_like(H);i=np.zeros_like(H);l=np.zeros_like(H)
    # Strictly positive latent plateau iff real condensed mass available.
    mixed=(H>=Hi)&(H<=Hl)&(Hl>Hi)
    if np.any(mixed):
        T[mixed]=Tm;v[mixed]=vi[mixed]
        # Bounded lever in the actual finite enthalpy plateau. The ratio
        # is in [0,1] by classification; this is not a stock clamp. Using
        # the same plateau endpoints avoids tiny negative I from evaluating
        # H_l-H_i and L_f*(W-V) in different floating-point orders.
        frac=(H[mixed]-Hi[mixed])/(Hl[mixed]-Hi[mixed])
        if np.any((frac<0)|(frac>1)):raise ArithmeticError('triple lever outside interval')
        l[mixed]=(w[mixed]-v[mixed])*frac;i[mixed]=(w[mixed]-v[mixed])-l[mixed]
        if np.any(i[mixed]<0):raise ArithmeticError('triple lever lost finite stock')
    cold=(~mixed)&(H<=Hi);warm=(~mixed)&~cold
    for m,kind,a,b in [(cold,'ice',lo,tm),(warm,'liquid',tm,hi)]:
        if not np.any(m):continue
        ss,ww,HH=s[m],w[m],H[m];a,b=a[m].copy(),b[m].copy()
        for _ in range(70):
            mid=(a+b)/2;great=candidate(mid,ss,ww,kind)[0]>HH
            a=np.where(great,a,mid);b=np.where(great,mid,b)
        TT=(a+b)/2;_,vv=candidate(TT,ss,ww,kind)
        T[m]=TT;v[m]=vv
        if kind=='ice':i[m]=ww-vv
        else:l[m]=ww-vv
    return tuple(z.reshape(shape) for z in (T,v,i,l))

def conserved(q):
    q=np.asarray(q,LD)
    if q.ndim!=2 or q.shape[1]!=8 or np.any(~np.isfinite(q)):raise ValueError('q8 required')
    s=q[:,0];w=q[:,5]
    if np.any((w<0)|(s<=w)):raise ValueError('invalid mass stock')
    u=q[:,1:4]/s[:,None];H=q[:,4]-s*np.sum(u*u,axis=1)/2
    return s,w,H,u

def phase_from_q(q,p):
    s,w,H,u=conserved(q);return equilibrium(s,w,H,p)

def pressure_entropy(T,s,w,v,i,l,p):
    """Only physically defined stable state; no hidden metastable extension."""
    T,s,w,v,i,l=np.broadcast_arrays(*[np.asarray(z,LD) for z in (T,s,w,v,i,l)])
    if np.any((v<0)|(i<0)|(l<0)|(s<=w)) or np.max(abs(v+i+l-w))>LD(1e-12)*max(1,np.max(w)):raise ValueError('invalid phase stock')
    d=s-w;R=LD(p.R)*d+LD(p.Rv)*v;pb=LD(p.g)*s;pref=th.psat(LD(p.tref),'ice');pd=pb*LD(p.R)*d/R;pv=pb*LD(p.Rv)*v/R
    out=d*th.phase_entropy(T,'dry',p)+v*th.phase_entropy(T,'vapour',p)-th._xln(LD(p.R)*d,pd/pref)-th._xln(LD(p.Rv)*v,pv/pref)
    for c,k in [(i,'ice'),(l,'liquid')]:
        mask=c>0
        if np.any(mask):out[mask]+=c[mask]*th.phase_entropy(T[mask],k,p)
    return out

def area_entropy(T,s,w,v,i,l,p):
    T,s,w,v,i,l=np.broadcast_arrays(*[np.asarray(z,LD) for z in (T,s,w,v,i,l)])
    if np.any((v<0)|(i<0)|(l<0)|(s<=w)) or np.max(abs(v+i+l-w))>LD(1e-12)*max(1,np.max(w)):raise ValueError('invalid phase stock')
    d=s-w;out=d*th.phase_entropy(T,'dry',p)+v*th.phase_entropy(T,'vapour',p)-th._xln(LD(p.R)*d,d)-th._xln(LD(p.Rv)*v,v)
    for c,k in [(i,'ice'),(l,'liquid')]:
        mask=c>0
        if np.any(mask):out[mask]+=c[mask]*th.phase_entropy(T[mask],k,p)
    return out
