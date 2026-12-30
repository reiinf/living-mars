"""Research-only caloric closure thermodynamically consistent with MK saturation.
Column enthalpy includes prescribed dry/vapour cp convention, not a local gas
internal-energy EOS. Q39 state layout supported (cold ice); warm equilibrium is
a separate finite, no-transport parcel interface.
"""
from dataclasses import dataclass
import numpy as np
TM=273.16
MIN=155.
MAX=310.

@dataclass(frozen=True)
class Parameters:
    R: float=188.92
    cp: float=735.
    g: float=3.71
    rotation: float=7.088e-5
    drag: float=0.
    cfl: float=.35
    Rv: float=461.5
    cpv: float=1871.5
    href: float=0.
    tref: float=180.
    ice_ref_h: float=270000.
    Tmin: float=155.
    Tmax: float=250.
    def __post_init__(self):
        v=(self.R,self.cp,self.g,self.rotation,self.drag,self.cfl,self.Rv,self.cpv,self.href,self.tref,self.ice_ref_h,self.Tmin,self.Tmax)
        if not np.all(np.isfinite(v)) or not(MIN<=self.Tmin<self.Tmax<=MAX and MIN<=self.tref<=TM):
            raise ValueError('invalid finite domain/reference')
        if self.R<=0 or self.Rv<=0 or self.g<=0 or self.cp<=self.R or self.cpv<=self.Rv or self.drag<0 or not 0<self.cfl<=.45:
            raise ValueError('invalid thermodynamic/dynamic coefficients')
        if np.min(phase_cp(np.array([MIN,TM]),'ice',self))<=0 or np.min(phase_cp(np.linspace(TM,MAX,151),'liquid',self))<=0:
            raise ValueError('nonpositive condensate heat capacity')
    @property
    def vapour_offset(self):
        return self.ice_ref_h+latent(self.tref,'ice',self)-self.cpv*self.tref

def _T(T):
    T=np.asarray(T)
    if np.any(~np.isfinite(T)) or np.any(T<MIN-1.e-10) or np.any(T>MAX+1.e-10):
        raise ValueError('temperature outside bounded research domain 155–310 K')
    return T

def _ice_logp(T):
    return 9.550426-5723.265/T+3.53068*np.log(T)-.00728332*T

def _liquid_logp(T):
    return 54.842763-6763.22/T-4.210*np.log(T)+.000367*T+np.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*np.log(T)+.014025*T)

# Small published fit discontinuity at triple point removed by a constant shift.
# Does not change any derivative, heat capacity, or latent-heat function.
LIQUID_LOG_OFFSET=float(_ice_logp(TM)-_liquid_logp(TM))

def logp(T,kind='ice'):
    T=_T(T)
    if kind=='ice':
        if np.any(T>TM+1e-10):raise ValueError('ice saturation above triple temperature')
        return _ice_logp(T)
    if kind=='liquid':
        if np.any(T<TM-1e-10):raise ValueError('liquid saturation below triple temperature')
        return _liquid_logp(T)+LIQUID_LOG_OFFSET
    raise ValueError('condensate phase required')

def psat(T,kind='ice'):
    return np.exp(logp(T,kind))

def derivatives(T,kind):
    T=_T(T)
    # Validate appropriate phase range.
    logp(T,kind)
    if kind=='ice':
        return 5723.265/T**2+3.53068/T-.00728332,-2*5723.265/T**3-3.53068/T**2
    a1=6763.22/T**2-4.210/T+.000367
    a2=-2*6763.22/T**3+4.210/T**2
    B=53.878-1331.22/T-9.44523*np.log(T)+.014025*T
    b1=1331.22/T**2-9.44523/T+.014025
    b2=-2*1331.22/T**3+9.44523/T**2
    t=np.tanh(.0415*(T-218.8));t1=.0415*(1-t*t);t2=-2*.0415*t*t1
    return a1+t1*B+t*b1,a2+t2*B+2*t1*b1+t*b2

def latent(T,kind,p):
    T=_T(T)
    # Clapeyron ideal gas/negligible condensed specific volume approximation.
    if kind=='ice':
        logp(T,kind)
        return p.Rv*(5723.265+3.53068*T-.00728332*T*T)
    d,_=derivatives(T,kind);return p.Rv*T*T*d

def phase_cp(T,kind,p):
    T=_T(T)
    if kind=='dry':return np.zeros_like(T)+p.cp
    if kind in ('vapour','vapor'):return np.zeros_like(T)+p.cpv
    if kind=='ice':
        logp(T,kind)
        return p.cpv-p.Rv*(3.53068-2*.00728332*T)
    d,dd=derivatives(T,kind)
    return p.cpv-p.Rv*(2*T*d+T*T*dd)

def phase_enthalpy(T,kind,p):
    T=_T(T)
    if kind=='dry':return p.cp*T
    hv=p.cpv*T+p.vapour_offset+p.href
    if kind in ('vapour','vapor'):return hv
    return hv-latent(T,kind,p)

def phase_entropy(T,kind,p):
    """Standard phase specific entropy at common pref=ice p*(tref).
    For gaseous species subtract gas constant * ln(actual partial pressure/pref).
    No gauge dependence: href is common water enthalpy zero.
    """
    T=_T(T)
    if kind=='dry':return p.cp*np.log(T/p.tref)
    sv=p.cpv*np.log(T/p.tref)+latent(p.tref,'ice',p)/p.tref
    if kind in ('vapour','vapor'):return sv
    return sv-p.Rv*(logp(T,kind)-logp(p.tref,'ice'))-latent(T,kind,p)/T

def sat_v(T,s,w,p,kind='ice'):
    s,w,T=np.broadcast_arrays(s,w,T)
    es=psat(T,kind);den=p.g*s-es
    return np.minimum(w,np.divide((p.R/p.Rv)*(s-w)*es,den,out=np.full_like(es,np.inf),where=den>0))

def _cold_guard(p):
    if p.Tmax>TM:raise ValueError('cold q layout cannot encode liquid; use warm_equilibrium()')

def _cold_mass(q,p):
    q=np.asarray(q)
    if q.ndim!=2 or q.shape[1]!=7 or not np.all(np.isfinite(q)):raise ValueError('invalid 7-component q')
    s=q[:,0];w=q[:,5];v=q[:,6];d=s-w;i=w-v
    if np.any(d<=0) or np.any(v<0) or np.any(i<0):raise ValueError('invalid mass/phase')
    u=q[:,1:4]/s[:,None]
    return s,u,w,v,d,i

def quantities(q,p,strict=True):
    _cold_guard(p)
    s,u,w,v,d,i=_cold_mass(q,p);H=q[:,4]-.5*s*np.sum(u*u,axis=1)-p.href*w
    # Analytic inverse of H=a*T²+b*T+c, cancellation-resistant positive root.
    a=.00728332*p.Rv*i
    b=p.cp*d+p.cpv*v+(p.cpv-3.53068*p.Rv)*i
    c=p.vapour_offset*(v+i)-5723.265*p.Rv*i
    D=H-c
    if np.any(D<=0):raise ValueError('thermal enthalpy outside positive-root domain')
    disc=b*b+4*a*D
    T=2*D/(b+np.sqrt(disc))
    if np.any(T<MIN-1e-10) or np.any(T>TM+1e-10) or (strict and (np.any(T<p.Tmin-1e-10) or np.any(T>p.Tmax+1e-10))):
        raise ValueError('temperature outside cold research domain')
    C=p.cp*d+p.cpv*v+phase_cp(T,'ice',p)*i
    R=p.R*d+p.Rv*v
    return s,u,T,R*T,w,v,d,i,C,R

def state(s,T,w,v,m,p,u=None):
    _cold_guard(p)
    s,T,w,v=(np.broadcast_to(z,(m.n,)) for z in (s,T,w,v));u=np.zeros((m.n,3)) if u is None else np.asarray(u,float)
    if u.shape!=(m.n,3) or np.any(T<p.Tmin) or np.any(T>p.Tmax):raise ValueError('state shape or temperature')
    E=p.cp*(s-w)*T+v*phase_enthalpy(T,'vapour',p)+(w-v)*phase_enthalpy(T,'ice',p)+.5*s*np.sum(u*u,axis=1)
    q=np.column_stack((s,s[:,None]*u,E,w,v));quantities(q,p);return q

def partial_pressure(q,p):
    s,u,T,PI,w,v,d,i,C,R=quantities(q,p)
    return p.g*s*p.Rv*v/R

def phase(q,p):
    s,u,T,PI,w,v,d,i,C,R=quantities(q,p)
    pv=p.g*s*p.Rv*v/R
    mask=(w>0)&((v<w)|(pv>psat(T,'ice')))
    if not mask.any():return q.copy()
    S,W,D=s[mask],w[mask],d[mask]
    H=q[mask,4]-.5*S*np.sum(u[mask]**2,axis=1)
    def candidate(t):
        vv=sat_v(t,S,W,p);return p.cp*D*t+vv*phase_enthalpy(t,'vapour',p)+(W-vv)*phase_enthalpy(t,'ice',p),vv
    lo=np.full(H.shape,p.Tmin);hi=np.full(H.shape,p.Tmax)
    E0,_=candidate(lo);E1,_=candidate(hi)
    tol=64*np.finfo(float).eps*np.maximum(1.,abs(H))
    if np.any(H<E0-tol) or np.any(H>E1+tol):raise ValueError('outside ice-only equilibrium enthalpy bracket')
    for _ in range(50):
        mid=.5*(lo+hi);high=candidate(mid)[0]>H
        hi=np.where(high,mid,hi);lo=np.where(high,lo,mid)
    out=q.copy();out[mask,6]=candidate(.5*(lo+hi))[1];quantities(out,p);return out

def _xln(x,y):
    # Longdouble preserves tiny near-equilibrium changes. Zero gas mass contributes zero.
    x,y=np.broadcast_arrays(np.asarray(x,np.longdouble),np.asarray(y,np.longdouble))
    if np.any(x<0) or np.any((x>0)&(y<=0)):raise ValueError('bad entropy mass/pressure')
    out=np.zeros_like(x);m=x>0;out[m]=x[m]*np.log(y[m]);return out

def entropy_pressure(q,p):
    q=np.asarray(q,np.longdouble)
    s,u,T,PI,w,v,d,i,C,R=quantities(q,p)
    pref=psat(np.longdouble(p.tref),'ice');pd=p.g*s*p.R*d/R;pv=p.g*s*p.Rv*v/R
    return d*phase_entropy(T,'dry',p)+v*phase_entropy(T,'vapour',p)+i*phase_entropy(T,'ice',p)-_xln(p.R*d,pd/pref)-_xln(p.Rv*v,pv/pref)

def entropy_area(q,p):
    q=np.asarray(q,np.longdouble)
    s,u,T,PI,w,v,d,i,C,R=quantities(q,p)
    return d*phase_entropy(T,'dry',p)+v*phase_entropy(T,'vapour',p)+i*phase_entropy(T,'ice',p)-_xln(p.R*d,d)-_xln(p.Rv*v,v)

def phase_derivative(q,p):
    s,u,T,PI,w,v,d,i,C,R=quantities(q,p)
    pv=p.g*s*p.Rv*v/R
    out=np.full_like(T,np.inf);m=v>0
    out[m]=p.Rv*np.log(psat(T[m],'ice')/pv[m])
    return out

def bound(q,m,p):
    s,u,T,PI,w,v,d,i,C,R=quantities(q,p)
    a=np.linalg.norm(u,axis=1)+np.sqrt((1+R/C)*PI/s)
    f=np.maximum(a[m.l],a[m.r])*m.length
    return p.cfl*np.min(m.area/m.accumulate(f,f))

def warm_equilibrium(s,w,H,p):
    """Scalar diagnostic: same conditional base p=g*s, given H excluding kinetic.
    Returns (T,vapour,ice,liquid), finite pure H2O equilibrium. No brine chemistry,
    nucleation, warm sphere transport, or pressure-dependent melting point.
    """
    if not np.all(np.isfinite((s,w,H))) or not 0<=w<s or not(p.Tmin<TM<p.Tmax):
        raise ValueError('invalid warm parcel / bracket')
    d=s-w
    def cand(T,kind):
        v=float(sat_v(T,s,w,p,kind));h=float(p.cp*d*T+v*phase_enthalpy(T,'vapour',p)+(w-v)*phase_enthalpy(T,kind,p));return h,v
    hi,vt=cand(TM,'ice');hl,vl=cand(TM,'liquid')
    if not np.isclose(vt,vl,rtol=1e-13,atol=1e-13):raise ArithmeticError('triple continuity')
    if hi<=H<=hl and hl>hi:
        l=(H-hi)/(hl-hi)*(w-vt);return TM,vt,w-vt-l,l
    if H<=hi:
        lo,up=p.Tmin,TM;kind='ice'
    else:
        lo,up=TM,p.Tmax;kind='liquid'
    if H<cand(lo,kind)[0] or H>cand(up,kind)[0]:raise ValueError('outside warm enthalpy bracket')
    for _ in range(55):
        mid=.5*(lo+up)
        if cand(mid,kind)[0]>H:up=mid
        else:lo=mid
    T=.5*(lo+up);_,v=cand(T,kind)
    return T,v,(w-v if kind=='ice' else 0.),(w-v if kind=='liquid' else 0.)
