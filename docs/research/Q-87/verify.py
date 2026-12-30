"""Independent finite packet oracle; does not use adjust contrast/coefficients."""
import model as m
import numpy as np
from scipy.optimize import brentq
import hashlib,json
from pathlib import Path
p=Path(__file__).parent
rng=np.random.default_rng(20261230);g=1.332
def state(s,x,T):
 return np.stack((s*(1-x),s*x,s*m.CP*(T-m.TR)),axis=-1)
def rt(A):
 s=A[:,:2].sum(axis=1);T=A[:,2]/(s*m.CP)+m.TR
 return m.q70.RT*(A[:,0]+g*A[:,1])/s*T
def scalar(A):
 s=A[:,:2].sum(axis=1);cap=s.prod()/s.sum();p=cap*A/s[:,None]
 def F(t):
  B=A+t*(p[::-1]-p);a,b=rt(B);return a-b
 if F(0)<=0:return A.copy(),0.
 # Interior first root from actual packet evaluation; full homogenization at t=1.
 if F(1-1e-8)<0:t=brentq(F,0,1-1e-8,xtol=1e-14)
 else:t=1.
 return A+t*(p[::-1]-p),t
rows=[]
for j in range(600):
 s=10**rng.uniform(-1,3,2);x=rng.uniform(0,1,2);T=rng.uniform(90,380,2)
 if j%5==0:x[j%2]=0
 if j%7==0:x[j%2]=1
 rows.append(state(s,x,T))
A=np.array(rows);B,d=m.adjust(A,g);V=np.array([scalar(a)[0] for a in A]);ts=np.array([scalar(a)[1] for a in A]);c=np.array([np.diff(rt(a))[0] for a in A])
stable=c>=0;assert np.array_equal(A[stable],B[stable])
er=np.max(abs(B-V)/np.maximum(1,abs(A)),axis=(1,2))
res=dict(cases=len(A),stable=int(stable.sum()),interior=int(np.sum((ts>0)&(ts<1))),homogeneous=int(np.sum(ts==1)),oracleRelative=float(er.max()),stableBitwise=True,stockRel=float(np.max(abs(A.sum(1)-B.sum(1))/np.maximum(1,abs(A).sum(1)))),layerMassRel=float(np.max(abs(A[:,:,:2].sum(2)-B[:,:,:2].sum(2))/A[:,:,:2].sum(2))),maxPosContrast=float(np.max(m.contrast(B,g))),interfaceEntropyMin=float(np.min(m.entropy_interface(B,g)-m.entropy_interface(A,g))),columnEntropyMin=float(np.min(m.entropy_column(B,g)-m.entropy_column(A,g))),columnEntropyNegative=int(np.sum(m.entropy_column(B,g)-m.entropy_column(A,g)<-1e-7)),adjustStats=d)
assert er.max()<1e-9 and res['stockRel']<1e-13 and res['layerMassRel']<1e-13 and res['maxPosContrast']<1e-12
# Independently integrate pressure entropy by scipy quadrature. Common interface
# pressure pi; upper interval p=0 to pi has integrable logarithmic endpoint.
from scipy.integrate import quad
def S(a,whole):
 ss=a[:,:2].sum(axis=1);T=m.TR+a[:,2]/(ss*m.CP);pi=m.G*ss[1];ps=m.G*sum(ss);ans=0.
 for j in range(2):
  C,I=a[j,:2];n=C+g*I;y=np.array([C,g*I])/n
  mix=sum(v*np.log(v) for v in y if v>0)
  mean=quad(np.log,pi if j==0 else 0.,ps if j==0 else pi,epsabs=1e-8)[0]/(m.G*ss[j]) if whole else np.log(pi)
  ans+=m.CP*ss[j]*np.log(T[j])-m.q70.RT*n*(mean+mix)
 return ans
ii=np.argsort(m.entropy_column(B,g)-m.entropy_column(A,g))[:11];ix=np.unique(np.r_[np.arange(0,600,13),ii])
for whole in (False,True):
 sfn=m.entropy_column if whole else m.entropy_interface;d0=np.array([S(B[j],whole)-S(A[j],whole) for j in ix]);d1=sfn(B[ix],g)-sfn(A[ix],g)
 res['independentColumnEntropyDifferenceMax' if whole else 'independentInterfaceEntropyDifferenceMax']=float(np.max(abs(d0-d1)))
res['counterexample']=dict(index=int(ii[0]),original=A[ii[0]].tolist(),adjusted=B[ii[0]].tolist(),interfaceEntropyGain=S(B[ii[0]],False)-S(A[ii[0]],False),columnEntropyGain=S(B[ii[0]],True)-S(A[ii[0]],True),densityContrastBefore=float(m.contrast(A[ii[:1]],g)[0]),densityContrastAfter=float(m.contrast(B[ii[:1]],g)[0]))
M=[]
for j in range(600):
 tot=rng.uniform(100,300);f=rng.uniform(.04,.12);x=rng.uniform(.005,.35,2);T=rng.uniform(130,250,2);M.append(state(tot*np.array([f,1-f]),x,T))
M=np.array(M);N,st=m.adjust(M,g);de=m.entropy_column(N,g)-m.entropy_column(M,g)
res['conditionalMarsRange']=dict(cases=len(M),adjusted=st['cells'],columnEntropyNegative=int(np.sum(de<-1e-7)),columnEntropyMin=float(de.min()))
res['sourceSha']=hashlib.sha256((p/'model.py').read_bytes()).hexdigest()
(p/'verification.json').write_text(json.dumps(res,indent=2));print(res)
