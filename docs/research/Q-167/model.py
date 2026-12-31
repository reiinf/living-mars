"""Large homogeneous sphere conditional optics; Q155 mechanics unmodified."""
from pathlib import Path
import numpy as np,sys,math,ctypes,subprocess,hashlib,importlib.util,functools,json
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
O=load('q167_q144',D/'Q-144/model.py')
RMAX=250.;XMAX=20000.
@functools.lru_cache(maxsize=1)
def lib():
 f=Path('/tmp/q167-'+O.sha(P/'bridge.cpp')[:12]+O.sha(D/'Q-14/ice/mie.cpp')[:12]+'.so')
 if not f.exists():subprocess.run(['g++','-O3','-fopenmp','-shared','-fPIC','-std=c++17',str(P/'bridge.cpp'),'-o',str(f)],check=True)
 l=ctypes.CDLL(str(f));t=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS');l.q167_mie.argtypes=[ctypes.c_int,t,t,t,t,ctypes.c_int];l.q167_mie.restype=ctypes.c_int;return l
def optical(T,r,lam,source='compiled',fine=None):
 if not math.isfinite(r) or not O.CORE<=r<=RMAX:raise ValueError('Q167 tested radius .8–250um')
 w=np.atleast_1d(np.asarray(lam,float));n,k=O.ri(T,w,source);x=np.ascontiguousarray(2*math.pi*r/w)
 if np.any(x>XMAX):raise ValueError('Q167 tested Mie x<=20000')
 n=np.ascontiguousarray(n);k=np.ascontiguousarray(k);a=np.empty((len(w),3))
 if fine is None: fine=int(r>100)
 if lib().q167_mie(len(w),x,n,k,a,fine):raise ArithmeticError('Mie physical guard')
 E,A,G=a.T;S=E-A
 if not np.all(np.isfinite(a)) or np.any((E<=0)|(A<0)|(S<0)|(abs(G)>1)):raise ArithmeticError('Mie passivity')
 return np.column_stack((E,S,S*G))
def intervals(lo,hi,knots,r,refine,solar=False):
 base=np.r_[lo,np.sort(knots[(knots>lo)&(knots<hi)]),hi]
 # Every RI source knot; spectral convergence separately tested. Uniform in size parameter.
 if solar:
  dx=2*math.pi*r*(1/base[:-1]-1/base[1:]);pieces=np.maximum(1,np.ceil(dx/(2/refine)).astype(int))
  edges=np.concatenate([1/np.linspace(1/a,1/b,k+1)[:-1] for a,b,k in zip(base[:-1],base[1:],pieces)]+[np.array([hi])])
 else:
  dx=2*math.pi*r/10000*np.diff(base);pieces=np.maximum(1,np.ceil(dx/(2/refine)).astype(int))
  edges=np.concatenate([np.linspace(a,b,k+1)[:-1] for a,b,k in zip(base[:-1],base[1:],pieces)]+[np.array([hi])])
 edges[0]=lo;edges[-1]=hi
 return O.gauss_intervals(edges,2)
@functools.lru_cache(maxsize=256)
def properties(T,r,source='compiled',refine=1,fine=None):
 if r<=100 and not fine and refine==1:return O.properties(T,r,source)
 if source!='compiled':raise ValueError('Q144 measured-only full broadband gaps')
 if not O.CORE<=r<=RMAX:raise ValueError('Q167 tested radius .8–250um')
 lam,wt=intervals(.1,5.,O.W,r,refine,True);b=wt*O.planck_lam(lam,O.SOLT);sw=b@optical(T,r,lam,source,fine)/b.sum()
 def band(lo,hi,tail=False):
  # Tail shortwave thermal source: inherited knots and refined midpoint only;
  # at r>100 full uniform-x quadrature evaluated for native bands.
  lo=max(lo,10000/O.W[-1]);knots=10000/O.W
  if tail:
   e=np.r_[lo,np.sort(knots[(knots>lo)&(knots<hi)]),hi]
   for _ in range(refine-1):e=np.sort(np.r_[e,(e[1:]+e[:-1])/2])
   nu,w=O.gauss_intervals(e,2);w*=O.planck_nu(nu,T)
  else:nu,w=intervals(lo,hi,knots,r,refine)
  return w@optical(T,r,10000/nu,source,fine)/w.sum()
 return sw,np.array([band(lo,hi) for lo,hi in O.BN]),band(2000,1e5,True)
def allmom(T,r,**kw):
 sw,b,tail=properties(T,r,**kw);return np.vstack((sw,b,tail))

def column_flux(Ts,T,q,N,S,mu,alb,source='compiled'):
 """Standalone optical flux, independent of dynamical support; caller must retain Q155 gate."""
 import inspect
 fn=O.column_flux;src=inspect.getsource(fn)
 src=src.replace("if r[j]>35:raise ValueError('Q107 coupled radius guard >35um; standalone Mie still possible')","if r[j]>RMAX:raise ValueError('Q167 tested radius >250um')")
 env=dict(fn.__globals__,properties=properties,RMAX=RMAX);exec(compile(src,'<Q167 standalone flux>','exec'),env)
 return env['column_flux'](Ts,T,q,N,S,mu,alb,source)

def flux_moments(Ts,T,q,M,S,mu,alb):
 """Q125 adding on summed 37-band layer moments; no change in finite particle stocks."""
 C=O.q125();gt,pr=C.q119.gas_tau(T,q);B=C.q119.planck_full(np.r_[Ts,T]);M=np.asarray(M);swm=M[:,0];b=M[:,1:-1];tail=M[:,-1:]
 CE,CS,CG=np.swapaxes(np.concatenate((b[:,C.q119.q89.idx],b[:,C.q119.OUT],tail),axis=1),0,2).transpose(0,2,1)
 ext=gt+CE;w=np.divide(CS,ext,out=np.zeros_like(CS),where=ext>0);ga=np.divide(CG,CS,out=np.zeros_like(CG),where=CS>0);t,ww,gg=C.delta(ext,w,ga);R,Tr,Em=C.rt(t,ww,gg,C.MU_LW);src=Em*B[1:];U,Dn=C.stack(R,Tr,src,src,.96*B[0],.04);groundLW=float((Dn[0]-U[0]).sum());airLW=np.sum(U[:2]+Dn[1:]-U[1:]-Dn[:2],axis=1);olr=float(U[2].sum())
 if S>0:
  a=np.stack([C.sw_slab(row[0],row[1]/row[0] if row[0]>0 else 0.,row[2]/row[1] if row[1]>0 else 0.,mu) for row in swm]);R,Tt,su,sd,di=a.T;direct=np.array([S*di[1]*di[0],S*di[1],S]);up=su*direct[1:];dn=sd*direct[1:];U,Dn=C.stack(R,Tt,up,dn,alb*direct[0],alb);groundSW=float((1-alb)*(Dn[0]+direct[0]));airSW=U[:2]+Dn[1:]+direct[1:]-U[1:]-Dn[:2]-direct[:2];ref=float(U[2])
 else:groundSW=ref=0.;airSW=np.zeros(2)
 frac=q[:,0]-q[:,5];frac/=frac.sum();out=np.r_[groundLW,airLW,olr,.92*groundSW,.08*groundSW*frac+airSW,ref]
 if abs(out[:4].sum())>1e-8 or abs(out[4:].sum()-S)>1e-8:raise ArithmeticError('matched SW/LW book')
 return out
