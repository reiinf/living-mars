"""Finite stable Q45 caloric equilibrium on mixed cold/warm sphere.
Intermediate transported I/L masses have no metastable temperature: project
directly from conserved mass, energy and momentum after shared Euler update.
"""
from pathlib import Path
import importlib.util,sys
import numpy as np
root=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
th=load('q49_q45_thermo',root/'Q-45'/'thermo'/'thermo.py')
prior=load('q49_q47_adapter',root/'Q-47'/'sphere'/'thermo_adapter.py')
Parameters=th.Parameters
TM=th.TM
phase_enthalpy,phase_cp,phase_entropy,psat=th.phase_enthalpy,th.phase_cp,th.phase_entropy,th.psat

def masses(q):
 q=np.asarray(q)
 if q.ndim!=2 or q.shape[1]!=8 or not np.all(np.isfinite(q)):raise ValueError('q8 shape/nonfinite')
 s,w,v,l=q[:,0],q[:,5],q[:,6],q[:,7];d=s-w;i=(w-v)-l
 tol=16*np.finfo(float).eps*np.maximum(w,v+l)
 if np.any(d<=0) or np.any(v<0) or np.any(l<0) or np.any(i < -tol):raise ValueError('invalid finite species')
 # Only dependent residual evaluation within arithmetic tolerance;
 # no change to conserved W,V,L. Actual independent donor checked in core.
 i=np.maximum(i,0.)
 return s,q[:,1:4]/s[:,None],w,v,d,i,l

def hmix(T,d,v,i,l,p):
 H=p.cp*d*T+v*phase_enthalpy(T,'vapour',p)
 for c,k in [(i,'ice'),(l,'liquid')]:
  a=c>0;H[a]+=c[a]*phase_enthalpy(T[a],k,p)
 return H

def cmix(T,d,v,i,l,p):
 C=p.cp*d+p.cpv*v
 for c,k in [(i,'ice'),(l,'liquid')]:
  a=c>0;C[a]+=c[a]*phase_cp(T[a],k,p)
 return C

def state(s,T,w,v,l,m,p,u=None):
 s,T,w,v,l=(np.broadcast_to(z,(m.n,)) for z in (s,T,w,v,l));u=np.zeros((m.n,3)) if u is None else np.asarray(u,float)
 i=w-v-l;d=s-w;tol=16*np.finfo(float).eps*np.maximum(w,v+l)
 if np.any(i< -tol) or np.any((i>tol)&(T>TM)) or np.any((l>0)&(T<TM)) or np.any(T<p.Tmin) or np.any(T>p.Tmax):raise ValueError('invalid stable phase state')
 i=np.where((T>TM)&(abs(i)<=tol),0.,np.maximum(i,0.))
 q=np.column_stack((s,s[:,None]*u,hmix(T,d,v,i,l,p)+.5*s*np.sum(u*u,axis=1),w,v,l))
 quantities(q,p);return q

def equilibrium(q,p):
 """Return projected q8 and T. Never uses incoming phase partition to solve E.
 Exact all-vapour branch, finite triple-point lever, vectorized stable branches.
 """
 s,u,w,v,d,i,l=masses(q);H=q[:,4]-.5*s*np.sum(u*u,axis=1)
 if not p.Tmin<TM<p.Tmax:raise ValueError('mixed phase domain requires Tmin<Tm<Tmax')
 T=np.empty_like(H);V=np.empty_like(H);L=np.zeros_like(H);tol=64*np.finfo(float).eps*np.maximum(1.,abs(H))
 tv=(H-w*(p.vapour_offset+p.href))/(p.cp*d+p.cpv*w)
 vap=np.zeros(len(s),dtype=bool)
 for k,mask in [('ice',(tv>=p.Tmin)&(tv<=TM)),('liquid',(tv>TM)&(tv<=p.Tmax))]:
  if mask.any():vap[mask]=w[mask]<=th.sat_v(tv[mask],s[mask],w[mask],p,k)
 T[vap]=tv[vap];V[vap]=w[vap]
 idx=np.flatnonzero(~vap)
 if len(idx):
  S,W,D,HH=s[idx],w[idx],d[idx],H[idx];tt=np.full_like(HH,TM)
  vv=th.sat_v(tt,S,W,p,'ice');vv2=th.sat_v(tt,S,W,p,'liquid');cond=W-vv
  if np.max(abs(vv-vv2))>1e-12*max(1.,float(W.max())):raise ArithmeticError('triple saturation mismatch')
  Em=p.cp*D*tt+vv*phase_enthalpy(tt,'vapour',p)+cond*phase_enthalpy(tt,'ice',p)
  Ep=p.cp*D*tt+vv*phase_enthalpy(tt,'vapour',p)+cond*phase_enthalpy(tt,'liquid',p)
  mix=(HH>=Em)&(HH<=Ep)
  if mix.any():
   ix=idx[mix];T[ix]=TM;V[ix]=vv[mix]
   # Using difference ratio times actual remaining condensed stock; no
   # independent source. Denominator zero only when no condensate.
   L[ix]=np.divide((HH[mix]-Em[mix])*cond[mix],Ep[mix]-Em[mix],out=np.zeros_like(HH[mix]),where=(Ep[mix]>Em[mix]))
  for kind,region,lo,hi in [('ice',HH<Em,p.Tmin,TM),('liquid',HH>Ep,TM,p.Tmax)]:
   if not region.any():continue
   ix=idx[region];SS,WW,DD,EE=s[ix],w[ix],d[ix],H[ix]
   def candidate(t):
    vv=th.sat_v(t,SS,WW,p,kind);cc=WW-vv
    h=p.cp*DD*t+vv*phase_enthalpy(t,'vapour',p)+cc*phase_enthalpy(t,kind,p)
    return h,vv
   lower=np.full_like(EE,lo);upper=np.full_like(EE,hi)
   if np.any(EE<candidate(lower)[0]-tol[ix]) or np.any(EE>candidate(upper)[0]+tol[ix]):raise ValueError('outside finite warm equilibrium bracket')
   # Stable monotone bracket. First attempt safeguarded Newton; fallback
   # bisection ensures no branch extrapolation.
   tt=(lower+upper)/2
   for _ in range(10):
    hh,vv=candidate(tt);diff=hh-EE;done=abs(diff)<=tol[ix]
    lower=np.where((diff<0)&~done,tt,lower);upper=np.where((diff>0)&~done,tt,upper)
    es=psat(tt,kind);den=p.g*SS-es;dlog,_=th.derivatives(tt,kind)
    dv=np.divide(vv*p.g*SS*dlog,den,out=np.zeros_like(tt),where=(den>0)&(vv<WW))
    cv=p.cp*DD+vv*p.cpv+(WW-vv)*phase_cp(tt,kind,p)+dv*th.latent(tt,kind,p)
    n=tt-diff/cv;n=np.where((n>=lower)&(n<=upper),n,(lower+upper)/2);tt=np.where(done,tt,n)
   for _ in range(48):
    hh,vv=candidate(tt);diff=hh-EE;done=abs(diff)<=tol[ix]
    if np.all(done):break
    lower=np.where((diff<0)&~done,tt,lower);upper=np.where((diff>0)&~done,tt,upper);tt=np.where(done,tt,(lower+upper)/2)
   hh,vv=candidate(tt)
   if np.any(abs(hh-EE)>4*tol[ix]):raise ValueError('equilibrium inversion residual')
   T[ix]=tt;V[ix]=vv
   if kind=='liquid':L[ix]=WW-vv
 out=np.asarray(q).copy();out[:,6]=V;out[:,7]=L
 masses(out)
 return out,T

def phase(q,p):return equilibrium(q,p)[0]

def _warm_decode(q,p):
 """Q47 fast decoder, bounded bisection fallback for endpoint residuals.
 No state/phase adjustment; validated actual frozen composition enthalpy.
 """
 try:return prior.quantities(q,p,kind='liquid')[2]
 except ValueError as ex:
  if str(ex)!='warm frozen inversion failed':raise
 s,u,w,v,d,i,l=masses(q);H=q[:,4]-.5*s*np.sum(u*u,axis=1)
 lo=np.full_like(H,max(p.Tmin,TM));hi=np.full_like(H,min(p.Tmax,th.MAX))
 def h(T):return p.cp*d*T+v*phase_enthalpy(T,'vapour',p)+l*phase_enthalpy(T,'liquid',p)
 tol=64*np.finfo(float).eps*np.maximum(1,abs(H));a,b=h(lo),h(hi)
 if np.any(H<a-tol) or np.any(H>b+tol):raise ValueError('warm frozen enthalpy outside supported bracket')
 low=abs(H-a)<=tol;high=(~low)&(abs(H-b)<=tol)
 T=np.where(low,lo,np.where(high,hi,.5*(lo+hi)))
 for _ in range(50):
  e=h(T)-H;done=abs(e)<=tol
  if np.all(done):break
  lo=np.where((e<0)&~done,T,lo);hi=np.where((e>0)&~done,T,hi)
  T=np.where(done,T,.5*(lo+hi))
 if np.any(abs(h(T)-H)>4*tol):raise ValueError('warm frozen fallback residual')
 return T

def quantities(q,p):
 """Decode calorically admissible individual cells (not unstable mixed preprojection)."""
 s,u,w,v,d,i,l=masses(q);H=q[:,4]-.5*s*np.sum(u*u,axis=1)
 tol=16*np.finfo(float).eps*np.maximum(w,v+l)
 # Positive liquid + residual ice within arithmetic noise is warm-only.
 im=i>tol;lm=l>0;mixed=im&lm
 T=np.empty_like(H)
 gas=~im&~lm
 if gas.any():T[gas]=(H[gas]-v[gas]*(p.vapour_offset+p.href))/(p.cp*d[gas]+p.cpv*v[gas])
 for kind,k in [('ice',im&~lm),('liquid',lm&~im)]:
  if k.any():T[k]=prior.quantities(q[k],p,kind=kind)[2] if kind=='ice' else _warm_decode(q[k],p)
 if mixed.any():
  T[mixed]=TM
  Hm=hmix(T[mixed],d[mixed],v[mixed],i[mixed],l[mixed],p)
  if np.any(abs(Hm-H[mixed])>256*np.finfo(float).eps*np.maximum(1,abs(H[mixed]))):raise ValueError('mixed condensates only calorically valid at triple point; project raw state')
 if np.any(T<p.Tmin-1e-10) or np.any(T>p.Tmax+1e-10):raise ValueError('caloric T outside domain')
 # Evaluation only at validated boundary; no E change.
 T=np.minimum(np.maximum(T,p.Tmin),p.Tmax)
 # Ignore arithmetic-only dependent residual on warm side for property evaluation.
 i=np.where((T>TM)&(i<=tol),0.,i)
 C=cmix(T,d,v,i,l,p);R=p.R*d+p.Rv*v
 return s,u,T,R*T,w,v,d,i,C,R,l

def partial_pressure(q,p):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p);return p.g*s*p.Rv*v/R

def entropy_pressure(q,p):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p);pref=psat(p.tref,'ice');pd=p.g*s*p.R*d/R;pv=p.g*s*p.Rv*v/R
 S=d*phase_entropy(T,'dry',p)+v*phase_entropy(T,'vapour',p)
 for c,k in [(i,'ice'),(l,'liquid')]:
  a=c>0;S[a]+=c[a]*phase_entropy(T[a],k,p)
 return S-th._xln(p.R*d,pd/pref)-th._xln(p.Rv*v,pv/pref)
def entropy_area(q,p):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p);S=d*phase_entropy(T,'dry',p)+v*phase_entropy(T,'vapour',p)
 for c,k in [(i,'ice'),(l,'liquid')]:
  a=c>0;S[a]+=c[a]*phase_entropy(T[a],k,p)
 return S-th._xln(p.R*d,d)-th._xln(p.Rv*v,v)
