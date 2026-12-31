"""Finite actual donor/heat kernel, independent entropy affinity and scalar root."""
import model as m
from pathlib import Path
import numpy as np,json,hashlib
from scipy.optimize import brentq
from scipy.integrate import quad
P=Path(__file__).parent
g0=1.3323846204202627
def sgas(a,g):
 s=a[:,:2].sum(axis=1);T=m.TR+a[:,2]/(s*m.CP);pi=m.G*s[1];ps=m.G*sum(s);ans=0.
 for j in range(2):
  cc,I=a[j,:2];nn=cc+g*I;y=np.array([cc,g*I])/nn
  mix=sum(v*np.log(v) for v in y if v>0)
  mean=quad(np.log,pi if j==0 else 0.,ps if j==0 else pi,epsabs=1e-8)[0]/(m.G*s[j])
  ans+=m.CP*s[j]*np.log(T[j])-m.q70.RT*nn*(mean+mix)
 return ans
def ss(t):return m.CP*np.log(t)-m.q70.RT*m.q70.log_sat(t)-m.q70.latent(t)/t
def soilT(u,z,C):
 if z==0:return m.TR+u/C
 return brentq(lambda t:C*(t-m.TR)+z*m.q70.hs(t)-u,85,200,xtol=1e-12)
def ent(u,a,z,C,g):
 t=soilT(u,z,C);return sgas(a,g)+C*np.log(t)+(z*ss(t) if z>0 else 0.)
def independent(u,a,z,C,g,x,hd):
 b=a.copy();b[0,0]-=x;b[0,2]-=x*hd
 return ent(u+x*hd,b,z+x,C,g)
q=json.loads((P.parent/'Q-93/verification.json').read_text())['phaseCounterexample']
A0=np.array(q['originalA']);U0=q['originalU'];M0=q['originalFrost'];C0=q['Csoil'];g=q['gamma'];counter=[]
for du in (-500.,0.,500.,1500.):
 U=U0+du;T=soilT(U,M0,C0);hd=m.q70.hg(T);initial=ent(U,A0,M0,C0,g)
 U1,B,M1,T1,dm,pe,pmr,st=m.donor_phase(np.array([U]),A0[None],np.array([M0]),np.array([C0]),g)
 # independently maximize exact entropy along the donor path near returned root;
 # central FD derivative at optimum, and small old-path vs new-path perturb.
 x=dm[0];de=ent(U1[0],B[0],M1[0],C0,g)-initial
 eps=1e-5;der=(independent(U,A0,M0,C0,g,x+eps,hd)-independent(U,A0,M0,C0,g,x-eps,hd))/(2*eps)
 der0=(independent(U,A0,M0,C0,g,-eps,hd)-initial)/(-eps)
 old=m.legacy_phase(np.array([U]),A0[None],np.array([M0]),np.array([C0]),g)
 oldde=ent(old[0][0],old[1][0],old[2][0],C0,g)-initial
 counter.append(dict(dU=du,oldS=oldde,dm=x,newS=de,analyticAffinityEndpoint=float(m.phase_kernel.affinity(m,B,T1,np.array([hd]),g)[0]),finiteDifferenceAtEnd=der,finiteDifferenceInitial=der0,Tground=T1[0],Tair=m.vars(B,g)[1][0,0],stats=st,energy=float(U1[0]+B.sum(axis=1)[0,2]-U-A0[:,2].sum()),mass=float(B[0,0,0]+M1[0]-A0[0,0]-M0)))
 assert de>=-1e-7 and abs(counter[-1]['energy'])<1e-6 and abs(counter[-1]['mass'])<1e-10
# Exact accepted Q99 failed 65N state, independent pressure-integral entropy.
failure=json.loads((P.parent/'Q-99/failure-state.json').read_text());j=15;g=failure['gamma']
U=failure['U'][j];A=np.array(failure['A'][j]);M=failure['frost'][j];C=failure['C'][j]
T0=soilT(U,M,C);hd=m.q70.hg(T0)
U1,B,M1,T1,dm,pe,pmr,st=m.donor_phase(np.array([U]),A[None],np.array([M]),np.array([C]),g)
de=ent(U1[0],B[0],M1[0],C,g)-ent(U,A,M,C,g)
blocker=dict(T0=T0,T1=T1[0],Tair0=m.vars(A[None],g)[1][0,0],Tair1=m.vars(B,g)[1][0,0],dm=dm[0],frost=M1[0],latentJm2=-dm[0]*m.q70.latent(T0),dS=de,stats=st,energy=float(U1[0]+B[0,:,2].sum()-U-A[:,2].sum()),mass=float(B[0,0,0]+M1[0]-A[0,0]-M),endpointAffinity=float(m.phase_kernel.affinity(m,B,T1,np.array([hd]),g)[0]))
assert abs(dm[0]+94.131003)<5e-6 and abs(de-49989.209)<.02 and abs(blocker['energy'])<1e-6 and abs(blocker['mass'])<1e-10
# Actual Q93 archive, heldout rows + ±100kJ/m², independent pressure integrals.
D=P.parent/'Q-93';man=json.loads((D/'adjusted-series-manifest.json').read_text());data=[]
for c in man['chunks']:
 p=D/c['name'];assert hashlib.sha256(p.read_bytes()).hexdigest()==c['sha'];data.append(np.load(p)['columns'])
Y=np.concatenate(data);n=18;F=m.q70.forcing(n,1374);gamma=F['noncondensables']['n']/F['noncondensables']['b'];cap=250*np.sqrt(F['yearDays']*86400/np.pi)
cl,il,cu,iu,frost,Tg,Tl,Tu,*_=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)]
cs=np.stack((cl,cu),-1);ii=np.stack((il,iu),-1);tt=np.stack((Tl,Tu),-1);aa=np.stack((cs,ii,(cs+ii)*m.CP*(tt-m.TR)),-1).reshape(-1,2,3)
rng=np.random.default_rng(20261231);ix=rng.choice(len(aa),256,replace=False);A=aa[ix];M=frost.ravel()[ix];T=Tg.ravel()[ix];C=np.full(len(ix),cap);U=C*(T-m.TR)+M*m.q70.hs(np.clip(T,85,200))+rng.uniform(-1e5,1e5,len(ix))
U1,B,M1,T1,dm,pe,pmr,st=m.donor_phase(U,A,M,C,gamma)
de=np.array([ent(U1[k],B[k],M1[k],C[k],gamma)-ent(U[k],A[k],M[k],C[k],gamma) for k in range(len(ix))])
assert de.min()>-1e-7 and np.array_equal(A[:,1,:],B[:,1,:]) and np.array_equal(A[:,0,1],B[:,0,1])
# Independent first directional derivative on interior events; no arbitrary fit.
afferrs=[];centralerrs=[];enderrs=[];blocked=0
for k in range(len(ix)):
 t=soilT(U[k],M[k],C[k]);ta=m.vars(A[k:k+1],gamma)[1][0,0]
 if abs(dm[k])>1e-5:
  hd=m.q70.hg(ta) if dm[k]>0 else m.q70.hg(t);eps=min(1e-5,abs(dm[k])/10)
  ana=float(m.phase_kernel.affinity(m,A[k:k+1],np.array([t]),np.array([hd]),gamma)[0]);fd=(independent(U[k],A[k],M[k],C[k],gamma,np.sign(dm[k])*eps,hd)-ent(U[k],A[k],M[k],C[k],gamma))/(np.sign(dm[k])*eps)
  afferrs.append(abs(ana-fd))
  if M[k]>eps and A[k,0,0]>eps:
   fc=(independent(U[k],A[k],M[k],C[k],gamma,eps,hd)-independent(U[k],A[k],M[k],C[k],gamma,-eps,hd))/(2*eps);centralerrs.append(abs(ana-fc))
  if M1[k]>1e-4 and B[k,0,0]>1e-4:
   e=m.phase_kernel.affinity(m,B[k:k+1],T1[k:k+1],np.array([hd]),gamma)[0];fd2=(independent(U[k],A[k],M[k],C[k],gamma,dm[k]+eps,hd)-independent(U[k],A[k],M[k],C[k],gamma,dm[k]-eps,hd))/(2*eps)
   enderrs.append(abs(e-fd2))
# Sensible heat over real macro dt; independent entropy and sign.
Uh,Bh,hs=m.finite_sensible(U,A,M,C,F['dtSeconds'],gamma)
dh=np.array([ent(Uh[k],Bh[k],M[k],C[k],gamma)-ent(U[k],A[k],M[k],C[k],gamma) for k in range(len(ix))])
assert dh.min()>-1e-7 and np.array_equal(A[:,:,:2],Bh[:,:,:2])
out=dict(modelSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),phaseSha=hashlib.sha256((P/'phase.py').read_bytes()).hexdigest(),counterexamples=counter,actualQ99blocker=blocker,heldoutCases=len(ix),heldoutPhase=st,heldoutIndependentSMin=float(de.min()),heldoutIndependentSum=float(de.sum()),phaseEnergy=float(np.max(abs(U1+B[:,:,2].sum(1)-U-A[:,:,2].sum(1)))),phaseMass=float(np.max(abs(B[:,0,0]+M1-A[:,0,0]-M))),phaseLocalEnergyMax=pe,analyticInitialVsOneSidedFDMax=float(max(afferrs)),analyticEndpointVsCentralFDMax=float(max(enderrs)),analyticInitialVsCentralFDMax=float(max(centralerrs)),heat=hs,heatIndependentSMin=float(dh.min()),heatEnergy=float(np.max(abs(Uh+Bh[:,:,2].sum(1)-U-A[:,:,2].sum(1)))))
bound=[]
for c,i,tg,ta,z in [(0,2,148,180,.1),(0,2,148,80,.1),(0,2,210,180,0),(1,2,150,180,1e-6),(20,2,135,180,0),(20,2,150,150,0)]:
 pp=np.array([[[c,i,(c+i)*m.CP*(ta-m.TR)],[150.,4.,154*m.CP*(170-m.TR)]]]);cc=np.array([1000000]);zz=np.array([z]);uu=cc*(tg-m.TR)+zz*m.q70.hs(np.clip(tg,85,200))
 f=m.donor_phase(uu,pp,zz,cc,1.332);json.dumps(f[-1],allow_nan=False)
 es=ent(f[0][0],f[1][0],f[2][0],cc[0],1.332)-ent(uu[0],pp[0],zz[0],cc[0],1.332)
 bound.append(dict(c=c,i=i,Tg=tg,Ta=ta,initialFrost=z,dm=float(f[4][0]),dS=es,stats=f[-1]))
 assert es>=-1e-7
# stable equal-temperature sensible heat exact and zero conductance exact.
a=np.array([[[20.,2.,22*m.CP*0],[150.,4.,154*m.CP*0]]]);u=np.array([0.]);zz=np.array([0]);cc=np.array([1000000])
h=m.finite_sensible(u,a,zz,cc,1000,1.332);assert np.array_equal(h[0],u) and np.array_equal(h[1],a)
h=m.finite_sensible(U,A,M,C,1000,gamma) # existing positive control
bad=[]
for c,i,tg,ta,z,g in [(20,0,145,180,1,1.332),(20,2,84,180,1,1.332),(20,2,145,180,1,2.0)]:
 a=np.array([[[c,i,(c+i)*m.CP*(ta-m.TR)],[150.,4.,154*m.CP*(170-m.TR)]]]);u=np.array([1e6*(tg-m.TR)+z*m.q70.hs(np.clip(tg,85,200))])
 try:m.donor_phase(u,a,np.array([z]),np.array([1e6]),g)
 except ValueError as ex:bad.append(str(ex))
 else:raise AssertionError('unsupported control accepted')
grid=np.linspace(85,200,1001);cp=m.CP-m.q70.derivatives(grid)[1]
out.update(boundary=bound,unsupported=bad,heatStableBitwise=True,cpSolidOnGridMin=float(cp.min()),cpSolidOnGridMax=float(cp.max()))
(P/'verification.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
