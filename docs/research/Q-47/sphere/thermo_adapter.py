"""Vectorized stable one-condensate-family warm/cold Q45 caloric interface.
q8=(sigma,mxyz,E,W,V,L), I=W-V-L. No metastable mixed/triple transport.
"""
from pathlib import Path
import importlib.util,sys
import numpy as np
root=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
thermo=load('q47_sphere_thermo',root/'Q-45'/'thermo'/'thermo.py')
Parameters=thermo.Parameters
TM=thermo.TM
phase_enthalpy,phase_cp,phase_entropy,psat=thermo.phase_enthalpy,thermo.phase_cp,thermo.phase_entropy,thermo.psat
def mass(q):
 q=np.asarray(q);s=q[:,0];w=q[:,5];v=q[:,6];l=q[:,7];i=w-v-l;d=s-w
 if q.ndim!=2 or q.shape[1]!=8 or not np.all(np.isfinite(q)) or np.any(d<=0) or np.any(v<0) or np.any(l<0) or np.any(i < -16*np.finfo(float).eps*np.maximum(w,v+l)):raise ValueError('invalid mass/phase')
 # Independent residual roundoff read only, do not modify any state.
 i=np.maximum(i,0.)
 return s,q[:,1:4]/s[:,None],w,v,d,i,l
def branch(q,p,kind='auto'):
 s,u,w,v,d,i,l=mass(q)
 H=q[:,4]-.5*s*np.sum(u*u,axis=1)
 vaporT=(H-w*(p.vapour_offset+p.href))/(p.cp*d+p.cpv*w)
 if kind not in ('auto','ice','liquid'):raise ValueError('invalid branch')
 if kind=='auto':
  if np.any(i>16*np.finfo(float).eps*np.maximum(w,v+l)) and np.any(l>0):raise RuntimeError('mixed ice/liquid transport outside stable one-family domain')
  if np.any(l>0):kind='liquid'
  elif np.any(i>16*np.finfo(float).eps*np.maximum(w,v+l)):kind='ice'
  elif np.all(vaporT<=TM):kind='ice'
  elif np.all(vaporT>=TM):kind='liquid'
  else:raise RuntimeError('cross-triple transport outside stable one-family domain')
 if kind=='ice' and np.any(l!=0):raise RuntimeError('liquid outside cold horizontal branch')
 if kind=='liquid' and np.any(i>16*np.finfo(float).eps*np.maximum(w,v+l)):raise RuntimeError('ice outside warm horizontal branch')
 lo=max(p.Tmin,thermo.MIN if kind=='ice' else TM);hi=min(p.Tmax,TM if kind=='ice' else thermo.MAX)
 if lo>=hi:raise RuntimeError('empty branch interval')
 return kind,lo,hi
def lift_branch(q,p,kind='auto'):
 # Stable one-condensate-family has only seven independent coordinates.
 # Validate redundant liquid coordinate before lifting it from W-V.
 # Do not clip or change sigma,W,V,E or momentum.
 k=branch(q,p,kind)[0];out=np.asarray(q).copy();c=out[:,5]-out[:,6]
 if np.any(c<0):raise ValueError('negative condensate stock')
 if k=='liquid':
  discrepancy=abs(out[:,7]-c);tol=16*np.finfo(float).eps*np.maximum(out[:,5],abs(out[:,6])+abs(out[:,7]))
  if np.any(discrepancy>tol):raise ValueError('redundant liquid coordinate violates warm manifold')
  out[:,7]=c
 elif np.any(out[:,7]!=0):raise ValueError('invalid cold manifold')
 return out
def frozen_H(T,d,v,c,p,kind):
 return p.cp*d*T+v*phase_enthalpy(T,'vapour',p)+c*phase_enthalpy(T,kind,p)
def frozen_C(T,d,v,c,p,kind):
 return p.cp*d+p.cpv*v+c*phase_cp(T,kind,p)
def quantities(q,p,strict=True,kind='auto'):
 s,u,w,v,d,i,l=mass(q);kind,lo,hi=branch(q,p,kind);c=i if kind=='ice' else l
 H=q[:,4]-.5*s*np.sum(u*u,axis=1)
 # Cold nonlinear quadratic inverse exactly Q45/Thermo; warm bounded Newton
 # on stable liquid caloric curve, no extrapolated metastable branches.
 if kind=='ice':
  a=.00728332*p.Rv*c;b=p.cp*d+p.cpv*v+(p.cpv-3.53068*p.Rv)*c
  k=p.vapour_offset*(v+c)-5723.265*p.Rv*c+p.href*(v+c)
  D=H-k
  if np.any(D<=0):raise ValueError('thermal enthalpy outside positive-root domain')
  T=2*D/(b+np.sqrt(b*b+4*a*D))
 else:
  T=(H-w*(p.vapour_offset+p.href))/(p.cp*d+p.cpv*w)
  # This is exact only for zero condensed stock; otherwise safeguarded Newton.
  active=c>0
  if np.any(active):
   dd,vv,cc,HH=d[active],v[active],c[active],H[active]
   L=np.full_like(HH,lo);U=np.full_like(HH,hi)
   Hlo=frozen_H(L,dd,vv,cc,p,kind);Hhi=frozen_H(U,dd,vv,cc,p,kind)
   tol=64*np.finfo(float).eps*np.maximum(1.,abs(HH))
   if np.any(HH<Hlo-tol) or np.any(HH>Hhi+tol):raise ValueError('warm frozen enthalpy outside supported bracket')
   tt=(L+U)/2
   for _ in range(12):
    fun=frozen_H(tt,dd,vv,cc,p,kind)-HH;cv=frozen_C(tt,dd,vv,cc,p,kind)
    done=abs(fun)<=tol
    U=np.where((fun>0)&~done,tt,U);L=np.where((fun<0)&~done,tt,L)
    n=tt-fun/cv
    n=np.where((n>=L)&(n<=U),n,(L+U)/2)
    tt=np.where(done,tt,n)
   if np.any(abs(frozen_H(tt,dd,vv,cc,p,kind)-HH)>4*tol):raise ValueError('warm frozen inversion failed')
   T=T.copy();T[active]=tt
 if np.any(T<lo-1e-10) or np.any(T>hi+1e-10):raise ValueError('temperature outside selected stable branch')
 # Tiny inverse arithmetic excursions only for evaluation of already valid endpoint.
 T=np.minimum(np.maximum(T,lo),hi)
 C=frozen_C(T,d,v,c,p,kind);R=p.R*d+p.Rv*v
 return s,u,T,R*T,w,v,d,i,C,R,l
def state(s,T,w,v,l,m,p,u=None):
 s,T,w,v,l=(np.broadcast_to(z,(m.n,)) for z in (s,T,w,v,l));u=np.zeros((m.n,3)) if u is None else np.asarray(u,float)
 i=w-v-l;d=s-w;tol=16*np.finfo(float).eps*np.maximum(w,v+l)
 if np.any(i < -tol):raise ValueError('invalid phase masses')
 i=np.where((l>0)&(abs(i)<=tol),0.,i)
 if np.any((i>0)&(T>TM)) or np.any((l>0)&(T<TM)) or np.any((i>0)&(l>0)) or np.any(T<p.Tmin) or np.any(T>p.Tmax):raise ValueError('invalid selected stable phase')
 # Evaluate only present condensate and allowed branch.
 E=p.cp*d*T+v*phase_enthalpy(T,'vapour',p)+.5*s*np.sum(u*u,axis=1)
 for c,k in [(i,'ice'),(l,'liquid')]:
  a=c>0;E[a]+=c[a]*phase_enthalpy(T[a],k,p)
 q=np.column_stack((s,s[:,None]*u,E,w,v,l));q=lift_branch(q,p);quantities(q,p);return q
def partial_pressure(q,p,kind='auto'):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p,kind=kind)
 return p.g*s*p.Rv*v/R
def phase(q,p,kind='auto'):
 kind,lo,hi=branch(q,p,kind)
 q=lift_branch(q,p,kind)
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p,kind=kind)
 c=i if kind=='ice' else l;pv=p.g*s*p.Rv*v/R
 mask=(w>0)&((c>0)|(pv>psat(T,kind)))
 if not mask.any():return q.copy()
 S,W,D=s[mask],w[mask],d[mask];H=q[mask,4]-.5*S*np.sum(u[mask]**2,axis=1)
 def candidate(t):
  vv=thermo.sat_v(t,S,W,p,kind);return frozen_H(t,D,vv,W-vv,p,kind),vv
 L=np.full_like(H,lo);U=np.full_like(H,hi);tol=64*np.finfo(float).eps*np.maximum(1.,abs(H))
 if np.any(H<candidate(L)[0]-tol) or np.any(H>candidate(U)[0]+tol):raise ValueError('phase projection crosses unsupported stable branch')
 # Solve monotone equilibrium enthalpy, finite W and fixed E.
 for _ in range(50):
  mid=.5*(L+U);high=candidate(mid)[0]>H;U=np.where(high,mid,U);L=np.where(high,L,mid)
 vv=candidate(.5*(L+U))[1];out=q.copy();out[mask,6]=vv
 if kind=='liquid':out[mask,7]=W-vv
 out=lift_branch(out,p,kind);quantities(out,p,kind=kind);return out
def entropy_area(q,p,kind='auto'):
 kind=branch(q,p,kind)[0];s,u,T,P,w,v,d,i,C,R,l=quantities(q,p,kind=kind);c=i if kind=='ice' else l
 return d*phase_entropy(T,'dry',p)+v*phase_entropy(T,'vapour',p)+c*phase_entropy(T,kind,p)-thermo._xln(p.R*d,d)-thermo._xln(p.Rv*v,v)
def entropy_pressure(q,p,kind='auto'):
 kind=branch(q,p,kind)[0];s,u,T,P,w,v,d,i,C,R,l=quantities(q,p,kind=kind);c=i if kind=='ice' else l;pref=psat(p.tref,'ice');pd=p.g*s*p.R*d/R;pv=p.g*s*p.Rv*v/R
 return d*phase_entropy(T,'dry',p)+v*phase_entropy(T,'vapour',p)+c*phase_entropy(T,kind,p)-thermo._xln(p.R*d,pd/pref)-thermo._xln(p.Rv*v,pv/pref)
def bound(q,m,p,kind='auto'):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p,kind=kind)
 a=np.linalg.norm(u,axis=1)+np.sqrt((1+R/C)*P/s);f=np.maximum(a[m.l],a[m.r])*m.length
 return p.cfl*np.min(m.area/m.accumulate(f,f))
