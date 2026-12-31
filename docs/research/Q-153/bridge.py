"""Conditional instantaneous equilibrium bound on Q117 sensible EOS transition.
Default finite relaxation remains unchanged/fail-closed. No finite completion
time is inferred from exponentially relaxing Q117 tau=600 s.
"""
from pathlib import Path
import sys,math,numpy as np
from scipy.optimize import brentq
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-147'))
import repair as r
x=r.x;q=r.q;q129=r.q129
OLD=q.sensible;OLDSTEP=q.step
EVENTS=[];PHASECALL=0
def equilibrium_sensible(A,U,M,C,dt,K=.1):
 A=np.asarray(A,float);A0=A.copy();z=q.geom(A);T=z['t'][0];Tg=q.soil(U,M,C);f=A[0,2];gas=A[0,:2].sum()
 if not (dt>0 and K>0 and f>0 and 85<=T<=200 and Tg>T and M==0):raise ValueError('equilibrium warm sensible not eligible')
 if not Tg>200:raise ValueError('no crossing warm reservoir')
 # Exact legacy sensible bracket must end at solid caloric boundary; no
 # generic rescue of arbitrary entropy or invalid physics.
 qmin=max(q.Ug(80.,M,C)-U,A[0,3]-q.H(200.,gas,f));lo=max(qmin,K*dt*(T-Tg))
 if lo!=qmin or lo>=0:raise ValueError('not warm solid support endpoint')
 def residual(B,v):
  return v-K*dt*(q.geom(B)['t'][0]-q.soil(U+v,M,C))
 B=A.copy();B[0,3]-=lo
 if residual(B,lo)<=1e-6 or q.geom(B)['t'][0]<200.-1e-10:raise ValueError('legacy support residual not positive')
 # Conditional fast-equilibrium at original fixed H. Given finite CO2 donor,
 # complete sublimation permitted only if entire constant-H path is within
 # support and undersaturated. At constant fixed loaded mass/pressure, c rises,
 # T falls monotonically (positive cp and L), so phase residual log(pc/psat)
 # increases along path. Nonpositive at final all-gas endpoint => all prior <=0.
 E=A.copy();E[0,0]+=f;E[0,2]=0.;g=q.geom(E);Te=g['t'][0]
 if not (85<=Te<=T<=200):raise ValueError('equilibrium all-gas thermal support')
 def affinity(B):
  zz=q.geom(B);return float(math.log(zz['x'][0])+zz['meanLog'][0]-q.log_sat(zz['t'][0]))
 a0=affinity(A);a1=affinity(E)
 if not (a0<=a1+1e-12 and a1<=-1e-11):raise ValueError('complete sublimation not equilibrium justified')
 book,Sph=q.check(E,U,M,A,U,M,C)
 if Sph<-1e-7:raise ValueError('equilibrium phase entropy')
 latent=q.CP*z['mass'][0]*(Te-T)
 latentExact=-f*q.latent(T)
 if abs(latent-latentExact)>1e-6:raise ValueError('equilibrium latent closure')
 # Existing finite implicit sensible law on equilibrium gas branch. Bracket
 # intersects spontaneous transfer, gas caloric support and ground support.
 # No H source; only U+Q and H_l-Q. Require root actually crosses 200 K.
 lo2=max(q.Ug(80.,M,C)-U,E[0,3]-q.H(400.,E[0,:2].sum(),0.),K*dt*(Te-Tg))
 def st(v):
  B=E.copy();B[0,3]-=v;return B
 if residual(st(lo2),lo2)>1e-6 or residual(E,0.)< -1e-6:raise ValueError('equilibrium sensible finite bracket')
 Q=brentq(lambda v:residual(st(v),v),lo2,0.,xtol=1e-10);B=st(Q);V=U+Q;zz=q.geom(B);endTg=q.soil(V,M,C)
 if not (200.<=zz['t'][0]<=endTg<=Tg and Te<=zz['t'][0] and zz['pc'][0]<=math.exp(q.log_sat(200.))):raise ValueError('equilibrium warm branch not supported')
 b,Sheat=q.check(B,V,M,E,U,M,C);bc,Stot=q.check(B,V,M,A,U,M,C)
 W=z['p'][1]*(zz['z']-z['z']);dh=B[:,3]-A[:,3];de=zz['E']-z['E'];workerr=float(np.max(abs(de-dh-np.array([-W,W]))))
 if min(Sheat,Stot)<-1e-7 or workerr>2e-6 or not np.array_equal(A[1],B[1]) or abs(B[0,0]-A[0,0]-f)>1e-9:raise ValueError('equilibrium heat/phase physical guard')
 return B,V,dict(heat=float(Q),S=float(Stot),phaseEntropy=float(Sph),heatEntropy=float(Sheat),convertedKg=float(f),latent=float(latent),latentExact=float(latentExact),mode='conditional fast phase equilibrium bound',rateKnown=False,initialAffinity=a0,endAffinity=a1,initialT=float(T),equilibriumT=float(Te),endT=float(zz['t'][0]),initialTg=float(Tg),endTg=float(endTg),oldBound=float(lo),oldResidual=float(residual(np.array([np.r_[A[0,:3],A[0,3]-lo],A[1]]),lo)),newBracket=[float(lo2),0.],newResidual=float(residual(B,Q)),pressure=z['p'].tolist(),partialPa=float(zz['pc'][0]),work=float(W),workError=workerr,ledgers=[book.tolist(),b.tolist(),bc.tolist()],equilibrium=E)
def conditional_sensible(A,U,M,C,dt,K=.1):
 try:return OLD(A,U,M,C,dt,K)
 except ValueError as ex:
  if str(ex)!='sensible finite endpoint domain':raise
  try:B,V,s=equilibrium_sensible(A,U,M,C,dt,K)
  except ValueError as ee:raise ValueError(str(ex)+'; conditional equilibrium rejected: '+str(ee))from ee
  EVENTS.append((PHASECALL,A.copy(),B.copy(),float(U),float(V),float(M),float(C),float(dt),float(K),s));return B,V,dict(heat=s['heat'],S=s['S'])
def phase_step(A,U,M,C,dt,tau,rad,cloud=True,couple=False,both=False):
 global PHASECALL
 PHASECALL+=1;first=len(EVENTS)
 B,V,Z,d=OLDSTEP(A,U,M,C,dt,tau,rad,cloud=cloud,couple=couple,both=both)
 for event in EVENTS[first:]:
  s=event[-1];d['lowerDm']-=s['convertedKg'];d['lowerLat']+=s['latentExact']
 # Keep legacy sensibleS = whole extra phase+sensible ΔS; no doublecounting.
 return B,V,Z,d
def step(A,U,M,h,solar,strict=True,conditional=False):
 global PHASECALL
 PHASECALL=0;EVENTS.clear()
 if not conditional:return (*r.step(A,U,M,h,solar,strict=strict),[])
 a=q.sensible;b=q.step;q.sensible=conditional_sensible;q.step=phase_step
 try:return (*r.step(A,U,M,h,solar,strict=strict),list(EVENTS))
 finally:q.sensible=a;q.step=b
