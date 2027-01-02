"""Finite contiguous dry Mojave Mars simulant conduction coupon, conditional
interpolation of publicly digitized primary cold-material curves. No hot
Q290 source, no atmosphere/pore phase, no extrapolation or new energy."""
from pathlib import Path
import hashlib,json,numpy as np,math
from scipy.linalg import solve_banded
P=Path(__file__).resolve().parent;D=P.parent
MEAS=json.loads((P/'measurements.json').read_text());REF=245.;SOL=88775.
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
class Material:
 def __init__(self,rho,pressure,constant=False):
  if rho not in (1540,1660):raise ValueError('only measured packing batches')
  self.rho=float(rho);self.press=float(pressure);self.constant=constant
  cp={r['band']:r for r in MEAS['cp']if r['rho']==rho};k={r['band']:r for r in MEAS['conductivity']if r['rho']==rho}
  self.tc=cp['cold']['T_K'];self.th=cp['warm']['T_K'];self.ktc=float(np.mean(k['cold']['Tband']));self.kth=float(np.mean(k['warm']['Tband']));self.lo=max(self.tc,self.ktc);self.hi=min(self.th,self.kth)
  pp=np.array([r['P_Pa']for r in k['cold']['rows']]);pw=np.array([r['P_Pa']for r in k['warm']['rows']]);assert np.array_equal(pp,pw)
  if not np.isfinite(pressure)or not pp[0]<=pressure<=pp[-1]:raise ValueError('pressure outside actual MMS figure interval')
  self.cpSlope=(cp['warm']['cp_JkgK']-cp['cold']['cp_JkgK'])/(self.th-self.tc);self.cpRef=cp['cold']['cp_JkgK']+self.cpSlope*(REF-self.tc)
  kc=float(np.interp(pressure,pp,[r['value']for r in k['cold']['rows']]));kh=float(np.interp(pressure,pp,[r['value']for r in k['warm']['rows']]))
  self.kSlope=(kh-kc)/(self.kth-self.ktc);self.kRef=kc+self.kSlope*(REF-self.ktc)
  if constant:
   T=268.5;self.cpRef+=self.cpSlope*(T-REF);self.kRef+=self.kSlope*(T-REF);self.cpSlope=self.kSlope=0.
  self._T(np.array([245.,292.]));assert min(self.cp(np.array([self.lo,self.hi])))>0 and min(self.k(np.array([self.lo,self.hi])))>0
 def _T(self,T):
  T=np.asarray(T,float)
  if np.any(~np.isfinite(T))or np.any(T<self.lo-1e-10)or np.any(T>self.hi+1e-10):raise ValueError(f'T outside joint measured interpolation support [{self.lo:.5f},{self.hi:.5f}] K')
  return T
 def cp(self,T):return self.cpRef+self.cpSlope*(self._T(T)-REF)
 def C(self,T):return self.rho*self.cp(T)
 def k(self,T):return self.kRef+self.kSlope*(self._T(T)-REF)
 def H(self,T):
  v=self._T(T)-REF;return self.rho*(self.cpRef*v+.5*self.cpSlope*v*v)
 def Phi(self,T):
  v=self._T(T)-REF;return self.kRef*v+.5*self.kSlope*v*v
 def invH(self,H):
  u=np.asarray(H,float)/self.rho
  v=u/self.cpRef if self.cpSlope==0 else 2*u/(self.cpRef+np.sqrt(self.cpRef**2+2*self.cpSlope*u));return self._T(REF+v)
 def invPhi(self,H):
  u=np.asarray(H,float);v=u/self.kRef if self.kSlope==0 else 2*u/(self.kRef+np.sqrt(self.kRef**2+2*self.kSlope*u));return self._T(REF+v)
 def metadata(self):return {k:getattr(self,k)for k in ('rho','press','constant','tc','th','ktc','kth','lo','hi','cpRef','cpSlope','kRef','kSlope')}

def geometry(refine):
 # Use the actual earlier reference thicknesses for a scale-sized coupon,
 # not the original hot material or a claim that the Martian source is MMS.
 meta=next(r for j in (D/'Q-188').glob('results-*.json')for r in json.loads(j.read_text())['cases']if r['label']=='large_hot');src=meta['source'];p=D/'Q-170'/f"{meta['sourceArchive']}.npz";z=np.load(p);receiver=float(z['dz'][1:].sum());source=src['depth'];nc=5*refine;nh=4*refine;dz=np.r_[np.full(nc,receiver/nc),np.full(nh,source/nh)];return dz,nc,dict(receiverThickness=receiver,sourceThickness=source,parentQ170=sha(p),referenceSourceSHA=sha(D/'Q-188/large_hot.npz'))

def flux(mat,T,d):return (mat.Phi(T[:-1])-mat.Phi(T[1:]))/d

def residual(mat,T,H0,dz,d,dt):
 f=flux(mat,T,d);net=np.r_[0.,f]-np.r_[f,0.];return dz*(mat.H(T)-H0)-dt*net,f

def step(mat,T0,dz,dt):
 T0=mat._T(T0);assert np.all(dz>0) and dt>0.;d=.5*(dz[:-1]+dz[1:]);H0=mat.H(T0);T=T0.copy()
 for it in range(50):
  r,f=residual(mat,T,H0,dz,d,dt);err=float(max(abs(r)))
  if err<1e-8:break
  k=mat.k(T);di=dz*mat.C(T);di[:-1]+=dt*k[:-1]/d;di[1:]+=dt*k[1:]/d;ab=np.zeros((3,len(T)));ab[1]=di;ab[0,1:]=-dt*k[1:]/d;ab[2,:-1]=-dt*k[:-1]/d;dv=solve_banded((1,1),ab,-r)
  # Newton stages must remain within the measured support, and actual
  # accepted state must obey maximum/minimum principle of finite conduction.
  s=1.
  for _ in range(30):
   cand=T+s*dv
   if min(cand)>=mat.lo and max(cand)<=mat.hi:
    rr,_=residual(mat,cand,H0,dz,d,dt)
    if max(abs(rr))<err or max(abs(rr))<1e-8:break
   s*=.5
  else:raise ArithmeticError('bounded thermal Newton failed')
  T=cand
 else:raise ArithmeticError('joint FV Newton iterations')
 if min(T)<min(T0)-2e-10 or max(T)>max(T0)+2e-10:raise ArithmeticError('finite thermal maximum principle')
 e=dz*(mat.H(T)-H0);total=float(np.sum(e,dtype=np.longdouble));assert abs(total)<1e-6
 return T,f,e,err,total,it+1

def face(mat,T,dz,idx):
 # Equal physical temperature at interface of contiguous same material.
 # Kirchhoff primitive linear over two half cells incl T-dependent k.
 p=mat.Phi(T[idx-1:idx+1]);v=(dz[idx]*p[0]+dz[idx-1]*p[1])/(dz[idx-1]+dz[idx]);return float(mat.invPhi(v))
