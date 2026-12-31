"""Independent scalar finite phase path (pressure quadrature), with exact
actual Q93 archives and 65N blocker. No inherited phase-kernel calls in oracle."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.optimize import brentq
from scipy.integrate import quad
import model as m
P=Path(__file__).parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def soil(U,M,C):
 if M==0:return m.TR+U/C
 f=lambda t:C*(t-m.TR)+M*m.q70.hs(t)-U
 if abs(f(85.))<1e-5:return 85.
 if abs(f(200.))<1e-5:return 200.
 return brentq(f,85,200,xtol=1e-12)
def raw(A,g):
 s=A[:,:2].sum(1);T=m.TR+A[:,2]/(s*m.CP);ps=m.G*sum(s);pi=m.G*s[1];pc=ps*A[0,0]/(A[0,0]+g*A[0,1]);return T,ps,pi,pc
def entropy(U,A,M,C,g):
 T,ps,pi,_=raw(A,g);s=A[:,:2].sum(1);t=soil(U,M,C)
 out=C*np.log(t)
 if M:out+=M*(m.CP*np.log(t)-m.q70.RT*m.q70.log_sat(t)-m.q70.latent(t)/t)
 for j,(lo,hi) in enumerate(((pi,ps),(0.,pi))):
  c,i=A[j,:2];nn=c+g*i;y=np.array([c,g*i])/nn
  mix=np.sum(y[y>0]*np.log(y[y>0]));L=quad(np.log,lo,hi,epsabs=1e-8)[0]/(m.G*s[j])
  out+=m.CP*s[j]*np.log(T[j])-m.q70.RT*nn*(L+mix)
 return out
def oracle(U,A,M,C,g):
 T0=soil(U,M,C);T,ps,pi,Pc=raw(A,g)
 if T0>200 and M==0:return 0.,'no frost',0.,0.
 r0=np.log(Pc)-m.q70.log_sat(T0) if Pc else -np.inf
 side=1. if r0>2e-10 else (-1. if r0<-2e-10 and M else 0.)
 if not side:return 0.,'inactive',0.,0.
 h=m.q70.hg(T[0] if side==1 else T0)
 # Independent finite stock and energy-supported bounds.
 if side==1:
  cap=min(A[0,0],(C*(200.-m.TR)+M*m.q70.hs(200.)-U)/(h-m.q70.hs(200.)))
 else:cap=min(M,(U-C*(85.-m.TR)-M*m.q70.hs(85.))/(h-m.q70.hs(85.)))
 cap=max(0.,cap)
 def state(a):
  x=side*a;B=A.copy();B[0,0]-=x;B[0,2]-=x*h;Z=M+x;V=U+x*h
  tn=soil(V,Z,C);Tn,Ps,Pi,Pc=raw(B,g)
  rr=np.log(Pc)-m.q70.log_sat(tn) if Pc else -np.inf
  return V,B,Z,tn,Tn,Ps,Pi,Pc,rr
 def oriented(a):
  _,B,_,tn,Tn,Ps,Pi,Pc,_=state(a)
  c,i=B[0,:2];s=c+i;nn=c+g*i
  # Different algorithm from implementation: evaluate exact pressure integral.
  L=quad(np.log,Pi,Ps,epsabs=1e-8)[0]/(m.G*s)
  mux=m.q70.hg(Tn[0])/Tn[0]-m.CP*np.log(Tn[0])+m.q70.RT*(np.log(c/nn)+L+nn/s*(np.log(Ps)-L)) if c else -np.inf
  ss=m.CP*np.log(tn)-m.q70.RT*m.q70.log_sat(tn)-m.q70.latent(tn)/tn
  mus=m.q70.hs(tn)/tn-ss
  return side*(h*(1/tn-1/Tn[0])+mux-mus)
 if cap<=0:return 0.,'domain',0.,0.
 # Saturation must be reached before directional sign reverses, or stock exhausted.
 end=state(cap)[-1];goal=brentq(lambda a:state(a)[-1],0.,cap,xtol=1e-12) if side*end<=0 else cap
 d=np.array([oriented(a) for a in np.linspace(0,goal,33)])
 # derivative nonincreasing oriented toward positive increment
 maxdiff=max(np.diff(d))
 assert maxdiff<=1e-7,(side,maxdiff,T0)
 if d[0]<=0:chosen=0.;why='initial adverse'
 elif d[-1]>=0:chosen=goal;why='saturation or finite bound'
 else:chosen=brentq(oriented,0.,goal,xtol=1e-12);why='affinity'
 v,B,Z,*_=state(chosen);dS=entropy(v,B,Z,C,g)-entropy(U,A,M,C,g)
 return side*chosen,why,float(maxdiff),float(dS)
# Independent physical sample from actual Q93 archived cells, fixed new seed.
D=P.parent/'Q-93';man=json.loads((D/'adjusted-series-manifest.json').read_text());data=[]
for c in man['chunks']:
 p=D/c['name'];assert sha(p)==c['sha'];data.append(np.load(p)['columns'])
Y=np.concatenate(data);n=18;F=m.q70.forcing(n,1374);gamma=F['noncondensables']['n']/F['noncondensables']['b'];cap=250*np.sqrt(F['yearDays']*86400/np.pi)
cl,il,cu,iu,frost,Tg,Tl,Tu,*_=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)]
cs=np.stack((cl,cu),-1);ii=np.stack((il,iu),-1);tt=np.stack((Tl,Tu),-1);aa=np.stack((cs,ii,(cs+ii)*m.CP*(tt-m.TR)),-1).reshape(-1,2,3)
rng=np.random.default_rng(55105);ix=rng.choice(len(aa),256,replace=False);A=aa[ix];M=frost.ravel()[ix];T=Tg.ravel()[ix];C=np.full(len(ix),cap);U=C*(T-m.TR)+M*m.q70.hs(np.clip(T,85,200))+rng.uniform(-1e5,1e5,len(ix))
b=json.loads((P.parent/'Q-99/failure-state.json').read_text());j=15;assert b['gamma']==gamma
A=np.concatenate((A,np.array(b['A'])[j:j+1]));M=np.r_[M,b['frost'][j]];C=np.r_[C,b['C'][j]];U=np.r_[U,b['U'][j]]
# Actual candidate set incl. inactive paths. Compare independent solver against
# vectorized implementation at same finite-state endpoints.
Ua,B,Ma,T1,dm,pe,pmr,stats=m.donor_phase(U,A,M,C,gamma)
rows=[]
for k in range(len(ix)+1):
 a,why,md,dS=oracle(U[k],A[k],M[k],C[k],gamma)
 de=entropy(Ua[k],B[k],Ma[k],C[k],gamma)-entropy(U[k],A[k],M[k],C[k],gamma)
 rows.append((a,why,md,dS,de,abs(a-dm[k])))
assert max(r[-1] for r in rows)<1e-7
assert min(r[4] for r in rows)>-1e-7
out=dict(modelSha=sha(P/'model.py'),phaseSha=sha(P/'phase.py'),cases=len(rows),moved=int(np.count_nonzero(dm)),sublimation=int(np.sum(dm<0)),condensation=int(np.sum(dm>0)),oracleMassAgreementMax=max(r[-1] for r in rows),maxOrientedDerivativeRise=max(r[2] for r in rows),oracleEntropyMin=min(r[3] for r in rows),actualEntropyMin=min(r[4] for r in rows),oracleEntropyAgreementMax=max(abs(r[3]-r[4])for r in rows),selectedBranchCounts={k:sum(r[1]==k for r in rows) for k in set(r[1] for r in rows)},blockerMassAgreement=rows[-1][-1])
(P/'path-qa.json').write_text(json.dumps(out,indent=2));print(out)
