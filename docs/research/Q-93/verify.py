"""Independent Q87 adapter identity + Q93 finite phase entropy diagnostic."""
import model as m
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util
from scipy.optimize import brentq
from scipy.integrate import quad
P=Path(__file__).parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);o=importlib.util.module_from_spec(s);sys.modules[name]=o;s.loader.exec_module(o);return o
old=load('q93_old_q87',P.parent/'Q-87/model.py')
sys.modules['model']=old
alt=load('q93_old_entropy',P.parent/'Q-87/entropy_adjust.py')
sys.modules['model']=m
rng=np.random.default_rng(20261230);g=1.332;rows=[]
for j in range(6000):
 if j<3000:s=10**rng.uniform(-1,3,2);x=rng.uniform(0,1,2);T=rng.uniform(90,380,2)
 else:
  tot=rng.uniform(100,300);f=rng.uniform(.04,.12);s=tot*np.array([f,1-f]);x=rng.uniform(.005,.35,2);T=rng.uniform(130,250,2)
 if j%5==0:x[j%2]=0
 if j%7==0:x[j%2]=1
 rows.append(np.stack((s*(1-x),s*x,s*m.CP*(T-m.TR)),axis=-1))
A=np.array(rows);B,d=m.adjust(A,g);V,prior=alt.adjust(A,g)
assert np.array_equal(B,V)
out=dict(sourceSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),q87ModelSha=hashlib.sha256((P.parent/'Q-87/model.py').read_bytes()).hexdigest(),q87AlternateSha=hashlib.sha256((P.parent/'Q-87/entropy_adjust.py').read_bytes()).hexdigest(),actualAdapterBitwise=True,cases=len(A),stats=d)
# Thermodynamic differential: S_s(T)=S_g(T,p_sat)-L/T, dS_s/dT=(cp-dL/dT)/T.
# Separate quadrature cp_s/T from anchor conditional 150K; trial finite differences.
def ss(t):return m.CP*np.log(t)-m.q70.RT*m.q70.log_sat(t)-m.q70.latent(t)/t
def cp_s(t):return m.CP-m.q70.derivatives(t)[1]
qerr=0.;derr=0.
for t in np.linspace(85.1,199.9,120):
 val=ss(150)+quad(lambda x:cp_s(x)/x,150,t,epsabs=1e-10)[0]
 qerr=max(qerr,abs(ss(t)-val))
 deriv=(ss(t+.001)-ss(t-.001))/.002
 derr=max(derr,abs(deriv-cp_s(t)/t))
out.update(solidEntropyQuadAbs=qerr,solidEntropyDerivativeAbs=derr)

# Actual held-out Q87 archive, random ground energy perturbation ±100kJ/m².
archive=P if '--q93' in sys.argv else P.parent/'Q-87';man=json.loads((archive/'adjusted-series-manifest.json').read_text());data=[]
for c in man['chunks']:
 p=archive/c['name'];assert hashlib.sha256(p.read_bytes()).hexdigest()==c['sha'];data.append(np.load(p)['columns'])
Y=np.concatenate(data);n=18;F=m.q70.forcing(n,1374);gamma=F['noncondensables']['n']/F['noncondensables']['b'];cap=250*np.sqrt(F['yearDays']*86400/np.pi)
cl,il,cu,iu,frost,Tg,Tl,Tu,*_=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)]
cs=np.stack((cl,cu),-1);ii=np.stack((il,iu),-1);tt=np.stack((Tl,Tu),-1);aa=np.stack((cs,ii,(cs+ii)*m.CP*(tt-m.TR)),-1).reshape(-1,2,3)
ix=rng.choice(len(aa),256,replace=False);A=aa[ix];m0=frost.ravel()[ix];T0=Tg.ravel()[ix];C=np.full(len(ix),cap);U=C*(T0-m.TR)+m0*m.q70.hs(np.clip(T0,85,200))+rng.uniform(-1e5,1e5,len(ix))
U1,B,m1,T1,dm,pe,pmr=m.local_phase(U,A,m0,C,gamma);audit=m.phase_audit(U,A,m0,U1,B,m1,T1,dm,C,gamma)
assert np.array_equal(A[:,1,:],B[:,1,:]) and np.array_equal(A[:,0,1],B[:,0,1])
# Independent gas entropy pressure coordinate numerical quadrature.
def Sgas(a,whole):
 s=a[:,:2].sum(axis=1);T=m.TR+a[:,2]/(s*m.CP);pi=m.G*s[1];ps=m.G*sum(s);ans=0.
 for j in range(2):
  cc,I=a[j,:2];nn=cc+gamma*I;y=np.array([cc,gamma*I])/nn
  mix=sum(v*np.log(v) for v in y if v>0)
  mean=quad(np.log,pi if j==0 else 0.,ps if j==0 else pi,epsabs=1e-8)[0]/(m.G*s[j]) if whole else np.log(pi)
  ans+=m.CP*s[j]*np.log(T[j])-m.q70.RT*nn*(mean+mix)
 return ans
def Sg(t,z,c):return c*np.log(t)+z*ss(t) if z>0 else c*np.log(t)
vals=[];errs=[];Terrors=[]
for k in np.flatnonzero(abs(dm)>1e-10):
 if m0[k]>0:
  def f(t):return C[k]*(t-m.TR)+m0[k]*m.q70.hs(t)-U[k]
  if f(85)>0 or f(200)<0:continue
  t=brentq(f,85,200,xtol=1e-12)
 else:t=m.TR+U[k]/C[k]
 if m1[k]>0 and not 85<=T1[k]<=200:continue
 t0,ok=m.ground_state(U[k:k+1],m0[k:k+1],C[k:k+1],T1[k:k+1]);assert ok[0];Terrors.append(abs(t-t0[0]))
 Gd=Sg(T1[k],m1[k],C[k])-Sg(t,m0[k],C[k]);dc=Sgas(B[k],True)-Sgas(A[k],True)+Gd;di=Sgas(B[k],False)-Sgas(A[k],False)+Gd
 tdc=m.entropy_column(B[k:k+1],gamma)[0]-m.entropy_column(A[k:k+1],gamma)[0]+m.ground_entropy(T1[k:k+1],m1[k:k+1],C[k:k+1])[0]-m.ground_entropy(t0,m0[k:k+1],C[k:k+1])[0]
 vals.append((dc,di,k));errs.append(abs(dc-tdc))
v=np.array(vals);out.update(heldoutCases=len(ix),heldoutPhaseAudit=audit,heldoutIndependentAudits=len(v),phaseIndependentSmin=float(v[:,0].min()),interfaceIndependentSmin=float(v[:,1].min()),phaseIndependentSNegative=int(np.sum(v[:,0]<-1e-7)),phaseIndependentDifferenceAbs=max(errs),preTerrorMax=max(Terrors),phaseLocalEnergyMax=pe,phaseMassMax=pmr,phaseCombinedEnergyMax=float(np.max(abs(U1+B[:,:,2].sum(axis=1)-U-A[:,:,2].sum(axis=1)))))
k=int(v[np.argmin(v[:,0]),2]);out['phaseCounterexample']=dict(originalA=A[k].tolist(),originalU=float(U[k]),originalFrost=float(m0[k]),Csoil=float(C[k]),gamma=gamma,afterA=B[k].tolist(),afterU=float(U1[k]),afterFrost=float(m1[k]),afterT=float(T1[k]),deltaMass=float(dm[k]),columnEntropyGain=float(v[np.argmin(v[:,0]),0]),interfaceEntropyGain=float(v[np.argmin(v[:,0]),1]))
out['archiveManifestSha']=hashlib.sha256((archive/'adjusted-series-manifest.json').read_bytes()).hexdigest();(P/('verification-new-season.json' if archive==P else 'verification.json')).write_text(json.dumps(out,indent=2));print(out)
