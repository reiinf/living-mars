"""Separate local conditional path: all latent energy supplied by finite ground.
NOT the Q99 seasonal operator, NOT inferred kinetics or seasonal remediation.
"""
import model as m,json,hashlib,numpy as np
from pathlib import Path
from scipy.optimize import brentq
from scipy.integrate import quad
P=Path(__file__).parent
def pure_s(t):return m.CP*np.log(t)-m.q70.RT*m.q70.log_sat(t)-m.q70.latent(t)/t
def soilT(U,z,C):
 if z==0:return m.TR+U/C
 return brentq(lambda t:C*(t-m.TR)+z*m.q70.hs(t)-U,85.,200.,xtol=1e-12)
def ent(U,A,z,C,g):
 s=A[:,:2].sum(1);temps=m.TR+A[:,2]/(s*m.CP);pi=m.G*s[1];ps=m.G*sum(s);S=0.
 for j in range(2):
  c,i=A[j,:2];n=c+g*i;y=np.array([c,g*i])/n;mix=sum(v*np.log(v) for v in y if v>0)
  mean=quad(np.log,pi if j==0 else 0.,ps if j==0 else pi,epsabs=1e-8)[0]/(m.G*s[j])
  S+=m.CP*s[j]*np.log(temps[j])-m.q70.RT*n*(mean+mix)
 t=soilT(U,z,C);return S+C*np.log(t)+(z*pure_s(t) if z else 0.)
def test(U,A,M,C,g,name):
 T0=soilT(U,M,C);hd=m.q70.hg(T0);L=m.q70.latent(T0);assert abs(hd-m.q70.hs(T0)-L)<1e-8
 E0=U+A[:,2].sum();S0=ent(U,A,M,C,g)
 def st(a):
  B=A.copy();B[0,0]+=a;B[0,2]+=a*hd;v=U-a*hd;z=M-a;t=soilT(v,z,C)
  pc=m.vars(B[None],g)[4][0];r=np.log(pc)-m.q70.log_sat(t)
  derivative=-m.phase_kernel.affinity(m,B[None],np.array([t]),np.array([hd]),g)[0]
  return v,B,z,t,pc,r,derivative
 initial=st(0)
 # Additional latent energy drawn from ground. No source: U decreases by a*h_g,
 # mass removal alone would have changed U by a*h_s, so latent a*L is exact difference.
 limit=(U-C*(85-m.TR)-M*m.q70.hs(85.))/(hd-m.q70.hs(85.))
 cap=min(M,max(0.,limit))*(1-1e-12)
 end=st(cap);goal=cap if end[5]<0 else brentq(lambda a:st(a)[5],0.,cap,xtol=1e-12)
 if initial[5]>=0 or initial[6]<=0:chosen=0.;why='initial adverse affinity or no sublimation'
 elif st(goal)[6]>=0:chosen=goal;why='saturation or finite stock/domain'
 else:chosen=brentq(lambda a:st(a)[6],0.,goal,xtol=1e-12);why='entropy-limited'
 v,B,z,t,pc,r,der=st(chosen);dS=ent(v,B,z,C,g)-S0
 assert dS>=-1e-7 and abs(v+B[:,2].sum()-E0)<1e-6 and abs(B[0,0]+z-A[0,0]-M)<1e-10
 return dict(case=name,TgroundBefore=T0,TairBefore=m.vars(A[None],g)[1][0,0],initialLogResidual=initial[5],initialOrientedAffinity=initial[6],sublimated=chosen,actualGroundLatentEnergy=chosen*L,groundTafter=t,gasTafter=m.vars(B[None],g)[1][0,0],logResidualAfter=r,orientedAffinityAfter=der,columnGroundDeltaS=dS,reason=why,energyError=v+B[:,2].sum()-E0,massError=B[0,0]+z-A[0,0]-M,remainingFrost=z)
x=json.loads((P/'failure-state.json').read_text());j=15;rows=[test(x['U'][j],np.array(x['A'][j]),x['frost'][j],x['C'][j],x['gamma'],'actual accepted blocker 65N')]
q=json.loads((P.parent/'Q-93/verification.json').read_text())['phaseCounterexample']
for du in (-500.,0.,500.,1500.):rows.append(test(q['originalU']+du,np.array(q['originalA']),q['originalFrost'],q['Csoil'],q['gamma'],f'old Q93 negative dU={du:g}'))
out=dict(modelSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),phaseSha=hashlib.sha256((P/'phase.py').read_bytes()).hexdigest(),failureStateSha=hashlib.sha256((P/'failure-state.json').read_bytes()).hexdigest(),cases=rows,note='Separate local conditional h_d=hs(Tground)+L(Tground) path draws exact finite latent energy from ground. No seasonal integration; not a kinetic law or universal remedy.')
(P/'latent-path.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,indent=2))
