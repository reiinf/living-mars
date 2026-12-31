"""Actual Q144 compiled broadband, exact quadrature and Mie arithmetic reuse.
No arbitrary T/r interpolation or publisher table redistribution."""
from pathlib import Path
import sys,hashlib,ctypes,subprocess,math,json,contextlib
from functools import lru_cache
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;sys.path.insert(0,str(D/'Q-150'));import coupled as coupled
O=coupled.O;C=coupled.C;Q=coupled.Q;K=coupled.K;P0=coupled.p
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
SOURCE={str(f.relative_to(D)):sha(f)for f in (D/'Q-144/model.py',D/'Q-144/mie_bridge.cpp',D/'Q-14/ice/mie.cpp',D/'Q-13/energy/opacity.json',D/'Q-150/coupled.py',D/'Q-145/dynamic.py',D/'Q-125/model.py')}
CACHE=json.loads((D/'Q-144/results.json').read_text())['dataHashes'];assert all(sha(O.CACHE/f)==h for f,h in CACHE.items())
BASE=O.properties;BASE_RAW=BASE.__wrapped__
@lru_cache(maxsize=1)
def lib():
 name='/tmp/q160-mie-'+sha(P/'reuse.cpp')[:16]+sha(D/'Q-14/ice/mie.cpp')[:12]+'.so'
 if not Path(name).exists():subprocess.run(['g++','-O3','-shared','-fPIC','-std=c++17',str(P/'reuse.cpp'),'-o',name],check=True,capture_output=True)
 l=ctypes.CDLL(name);t=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS');l.q160_mie.argtypes=[ctypes.c_int,t,t,t,t];l.q160_mie.restype=ctypes.c_int;return l
def mie_raw(x,n,k,fast=True):
 x,n,k=map(lambda x:np.ascontiguousarray(x,dtype=float),(x,n,k));o=np.empty((len(x),3));f=lib().q160_mie if fast else O.lib().q144_mie
 if f(len(x),x,n,k,o):raise ArithmeticError('Q14 Mie physical guard')
 return o
def optical(T,r,w,fast=True):
 if not math.isfinite(r) or not O.CORE<=r<=100:raise ValueError('sphere radius .8–100um, no clipping')
 w=np.atleast_1d(np.asarray(w,float));n,k=O.ri(T,w,'compiled');o=mie_raw(2*math.pi*r/w,n,k,fast);E,A,G=o.T;S=E-A
 if not np.all(np.isfinite(o)) or np.any((E<=0)|(A<0)|(S<0)|(abs(G)>1)):raise ArithmeticError('Mie passivity')
 return np.column_stack((E,S,S*G))
# Quadrature construction identical to Q144, same node order, groups and
# original dot products; only repeated independent setup eliminated.
GX,GW=np.polynomial.legendre.leggauss(2)
def gauss(edges):
 lo,hi=edges[:-1],edges[1:];mid=(lo+hi)/2;half=(hi-lo)/2
 return (mid[:,None]+half[:,None]*GX).ravel(),(half[:,None]*GW).ravel()
@lru_cache(maxsize=2)
def fixed(refine=1):
 blocks=[]
 for lo,hi in (*O.BN,(2000,10000/.1)):
  L=max(lo,10000/O.W[-1]);knots=10000/O.W;knots=np.sort(knots[(knots>L)&(knots<hi)]);edges=np.r_[L,knots,hi]
  if refine>1:edges=np.sort(np.r_[edges,(edges[1:]+edges[:-1])/2])
  nu,wt=gauss(edges);lam=10000/nu;blocks.append((lam,wt,nu))
 return tuple(blocks)
def solar_grid(r,refine):
 lo,hi=.1,5.;base=np.r_[lo,O.W[(O.W>lo)&(O.W<hi)],hi];dx=2*math.pi*r*(1/base[:-1]-1/base[1:]);pieces=np.maximum(1,np.ceil(dx/(2/refine)).astype(int))
 edges=np.concatenate([1/np.linspace(1/a,1/b,k+1)[:-1]for a,b,k in zip(base[:-1],base[1:],pieces)]+[np.array([hi])]);edges[0]=lo;edges[-1]=hi;lam,wt=gauss(edges);return lam,O.planck_lam(lam,O.SOLT)*wt
def candidate_raw(T,r,source='compiled',refine=1,*,fast=True):
 # No lookup domain extension; exact fallback for unsupported source or
 # unvalidated quadrature mode; no clipping/rounding T/r.
 if source!='compiled' or refine not in (1,2):return BASE_RAW(T,r,source,refine)
 if not math.isfinite(r) or not O.CORE<=r<=100:raise ValueError('sphere radius .8–100um, no clipping')
 O.ri(T,np.array([.1,5.]),source) # same source guard before band calculations
 sw,swW=solar_grid(r,refine);bl=fixed(refine);lam=np.concatenate([sw,*[x[0]for x in bl]])
 # A concatenated call to unchanged RI interpolation and original/reused
 # exact native Mie; per-band sums kept in identical order/dot product.
 M=optical(T,r,lam,fast);start=len(sw);out=[swW@M[:start]/swW.sum()]
 for j,(w,wt,nu)in enumerate(bl):
  end=start+len(w);weight=wt if j!=len(bl)-1 else wt*O.planck_nu(nu,T)
  out.append(weight@M[start:end]/weight.sum());start=end
 return out[0],np.array(out[1:-1]),out[-1]
@lru_cache(maxsize=128)
def candidate(T,r,source='compiled',refine=1):return candidate_raw(T,r,source,refine)
@lru_cache(maxsize=128)
def batch_original(T,r,source='compiled',refine=1):return candidate_raw(T,r,source,refine,fast=False)
@contextlib.contextmanager
def scoped(method):
 if O.properties is not BASE:raise RuntimeError('nested Q160 scope')
 try:O.properties={'base':BASE,'batch':batch_original,'reuse':candidate}[method];yield
 finally:O.properties=BASE
def reset():BASE.cache_clear();candidate.cache_clear();batch_original.cache_clear()
def bits(a,b):
 a,b=np.asarray(a),np.asarray(b);return a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()
