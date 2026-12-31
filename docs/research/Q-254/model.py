"""Finite conditional thermal network with archived conductances; no gas transfer."""
import numpy as np,math,json,sys,importlib.util
from pathlib import Path
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,rel):
 s=importlib.util.spec_from_file_location(name,D/rel);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
x=load('q254_q248','Q-248/model.py');q=x.q
SOL=x.SOL;TM=q.TM
# Q202 exact dry Shomate continuation above 310K, normalized at 310.
AA,BB,CC,DD,EE=140.8749,47.15201,-12.22770,1.721771,-3.147210
def cp(T):
 t=T/1000;return AA+BB*t+CC*t*t+DD*t**3+EE/t**2
def ih(T):
 t=T/1000;return 1000*(AA*t+BB*t*t/2+CC*t**3/3+DD*t**4/4-EE/t)
def h(T):return T if T<=310 else 310+(ih(T)-ih(310))/cp(310)
def ss(T):
 if T<=310:return math.log(T/TM)
 def p(t):return AA*math.log(t)+BB*t+CC*t*t/2+DD*t**3/3-EE/(2*t*t)
 return math.log(310/TM)+(p(T/1000)-p(.310))/cp(310)
class Bank:
 def __init__(self,a):
  self.a=a;self.d,self.w,self.V,self.C=[float(a.get(k,0))for k in ('d','w','V','C')]
  self.lo=q.melt(self.d,self.w,self.V,0.);self.hi=q.melt(self.d,self.w,self.V,1.)
  self.low=self.U(self.lo);self.high=self.U(self.hi)
  self.umin=self.U(q.at(q.LO,self.d,self.w,self.V,0.));self.umax=self.U(q.at(q.HI,self.d,self.w,self.V,1.))
 def U(self,s):return s['U']+self.C*s['T']
 def state(self,E):
  if not self.umin-1e-8<=E<=self.umax+1e-8:raise ValueError('wet bank outside Q218 155–310 K')
  # all-vapor analytical check, eliminates most receiver roots
  T=(E-self.w*q.old.OFF)/(self.d*q.CV+self.w*(q.CPV-q.RV)+self.C)
  if q.LO<=T<=q.HI and self.w>0:
   pv=self.w*q.RV*T/self.V;pd=self.d*q.R*T/self.V;kind='ice'if T<TM else 'liquid';vi=q.VI if T<TM else q.VL
   if math.log(pv)-q.log_sat(T,kind)-(pd+pv-q.PR)*vi/(q.RV*T)<=0:
    s=q.state_fixed(T,self.d,self.w,self.V,self.w,0.,0.);return self.out(s)
  if E<self.low:
   f=0.;t=brentq(lambda T:self.U(q.at(T,self.d,self.w,self.V,f))-E,q.LO,self.lo['T'],xtol=1e-10)
   s=q.at(t,self.d,self.w,self.V,f)
  elif E>self.high:
   f=1.;t=brentq(lambda T:self.U(q.at(T,self.d,self.w,self.V,f))-E,self.hi['T'],q.HI,xtol=1e-10)
   s=q.at(t,self.d,self.w,self.V,f)
  elif self.high-self.low<1e-8:s=self.lo
  else:
   f=brentq(lambda F:self.U(q.melt(self.d,self.w,self.V,F))-E,0.,1.,xtol=1e-12);s=q.melt(self.d,self.w,self.V,f)
  return self.out(s)
 def out(self,s):return dict(T=s['T'],U=self.U(s),S=s['S']+self.C*math.log(s['T']/TM),l=s['l'],i=s['i'],v=s['v'],P=s['P'],xv=s['xv'])
def edges(s,index,khot=.041,ksoil=.030312493036990663,bypass=False):
 src=json.load(open(D/'Q-208/results-mineral.json'))['source'];kref=src['lambdaSoil'];ratio=ksoil/kref;raw=np.load(D/'Q-188/large_hot.npz')['K'][0]
 e=[(0,1,.30554992981286594*ratio)]+[(j+1,j+2,float(raw[j])*ratio)for j in range(5)]
 if s['sourceC']:
  dz=src['depth']/src['n'];fr=src['fraction'];contact=fr/(.5*src['bottomDz']/ksoil+.5*dz/khot);inner=fr*khot/dz
  e.append((0 if bypass else 2+index,7,contact));e.extend((7+j,8+j,inner)for j in range(3))
 return e
class Network:
 def __init__(self,s,e):
  self.banks=[Bank(s['pore']),Bank(s['receiver'])]
  self.C=np.r_[s['soilC'],s['sourceC']];self.dry=len(s['soilC'])
  self.e=e;self.U0=np.r_[s['pore']['U'],s['receiver']['U'],[ci*h(t)for ci,t in zip(s['soilC'],s['soilT'])],np.array(s['sourceC'])*np.array(s['sourceT'])]
 def state(self,U):
  a,b=[w.state(float(E))for w,E in zip(self.banks,U[:2])]
  T=[];S=[]
  for j,(E,ci)in enumerate(zip(U[2:],self.C)):
   u=float(E/ci)
   if j>=self.dry:t=u;v=math.log(t/TM)
   else:
    if u>h(350.)+1e-10 or u<q.LO:raise ValueError('dry node outside Q202 155–350 K')
    t=u if u<=310 else brentq(lambda T:h(T)-u,310.,350.,xtol=1e-10);v=ss(t)
   T.append(t);S.append(ci*v)
  return np.r_[a['T'],b['T'],T],np.r_[a['S'],b['S'],S],a,b
 def step(self,U,T,S,dt):
  F=np.array([dt*k*(T[j]-T[i])for i,j,k in self.e]);d=np.zeros(len(U))
  for (i,j,k),f in zip(self.e,F):d[i]+=f;d[j]-=f
  z=U+d;T1,S1,a,b=self.state(z)
  if min(T1)<min(T)-1e-8 or max(T1)>max(T)+1e-8:raise ValueError('finite maximum principle')
  if sum(S1-S)<-1e-7:raise ValueError('negative entropy')
  if abs(sum(z)-sum(U))>1e-6:raise ArithmeticError('heat ledger')
  return z,T1,S1,a,b,F
 def modes(self):
  T,*_=self.state(self.U0);ca=[]
  for b,t in zip(self.banks,T):
   ca.append((b.U(q.at_equil(t+.01,b.d,b.w,b.V))-b.U(q.at_equil(t-.01,b.d,b.w,b.V)))/.02)
  C=np.r_[ca,self.C];L=np.zeros((len(C),len(C)))
  for i,j,k in self.e:L[i,i]+=k;L[j,j]+=k;L[i,j]-=k;L[j,i]-=k
  eig=np.linalg.eigvalsh(L/np.sqrt(C[:,None]*C[None,:]));return dict(capacities=C.tolist(),slowestLinearS=1/min(eig[eig>1e-12]),fastestLinearS=1/max(eig),pairCsumMaxDt=float(min(C[np.diag(L)>0]/np.diag(L)[np.diag(L)>0])))
