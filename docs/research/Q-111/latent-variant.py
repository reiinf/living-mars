"""Finite surface-latent donor phase path and finite sensible heat; no inferred kinetic rate.
Uses actual Q93 conditional hydrostatic/thermodynamic state via passed model.
"""
import numpy as np

def ground(m,U,M,C,guess):
 T,ok=m.ground_state(U,M,C,guess)
 bad=np.flatnonzero((~ok)|(T<80)|(T>400))
 if len(bad):
  j=int(bad[0]);f=float(M[j]);lo=C[j]*(85-m.TR)+(f*m.q70.hs(85.) if f>0 else 0.);hi=C[j]*(200-m.TR)+(f*m.q70.hs(200.) if f>0 else 0.)
  raise ValueError(f'unsupported finite preground state row {j}: U={U[j]:.17g}, frost={f:.17g}, C={C[j]:.17g}, Treturned={T[j]:.17g}, U85={lo:.17g}, U200={hi:.17g}, guess={guess[j]:.17g}, ok={bool(ok[j])}')
 return T

def S(m,U,A,M,C,T,g):
 return m.entropy_column(A,g)+m.ground_entropy(T,M,C)

def affinity(m,A,Tg,hd,g):
 """Derivative of total column+ground entropy for positive frost increment.
 Upper mass/H fixed, actual weight/partial pressure varies with lower C."""
 ss,Ta,Ps,Pi,*_=m.vars(A,g);c,i=A[:,0,0],A[:,0,1];s=ss[:,0];n=c+g*i;t=Ta[:,0]
 L=np.log(Pi)+Ps/(m.G*s)*np.log1p(s/ss[:,1])-1
 xc=c/n;lnx=np.full_like(xc,-np.inf);np.log(xc,out=lnx,where=xc>0)
 mu_g=m.q70.hg(t)/t-m.CP*np.log(t)+m.q70.RT*(lnx+L+n/s*(np.log(Ps)-L))
 hs=m.q70.hs(Tg);sice=m.CP*np.log(Tg)-m.q70.RT*m.q70.log_sat(Tg)-m.q70.latent(Tg)/Tg
 mu_s=hs/Tg-sice
 return hd*(1/Tg-1/t)+mu_g-mu_s

def sensible(m,U,A,M,C,h,g,K=.1):
 """Finite implicit heat Q=K*dt*(Ta_after-Tg_after), positive into ground.
 Fixed species/frost, no external energy, no temperature crossing."""
 U,A,M,C=(np.asarray(a,dtype=float) for a in (U,A,M,C))
 if not np.isfinite(h) or h<0 or not np.isfinite(K) or K<0:raise ValueError('heat controls')
 s,T,*_=m.vars(A,g);Ca=m.CP*s[:,0];Ta=T[:,0]
 Tg=ground(m,U,M,C,np.clip(m.TR+U/C,85,200));Q=np.zeros_like(Tg)
 if h==0 or K==0:return U.copy(),A.copy(),dict(heatTransfer=0.,heatSMin=0.,heatSGain=0.,heatSNegative=0,heatResidual=0.)
 # Following Newton from Q=0: cap trial to finite temperature-domain interval.
 # Temperature bounds are only support constraints, not target T or heat injection.
 lowT=np.where(M>0,85.,80.);highT=np.where(M>0,200.,400.)
 hslo=np.zeros_like(Tg);hshi=hslo.copy();ice=M>0
 if np.any(ice):hslo[ice]=M[ice]*m.q70.hs(lowT[ice]);hshi[ice]=M[ice]*m.q70.hs(highT[ice])
 vlo=C*(lowT-m.TR)+hslo-U;vhi=C*(highT-m.TR)+hshi-U
 vlo=np.maximum(vlo,Ca*(Ta-400.));vhi=np.minimum(vhi,Ca*(Ta-80.))
 for _ in range(10):
  Tn=ground(m,U+Q,M,C,Tg);air=Ta-Q/Ca;res=Q-K*h*(air-Tn)
  if np.max(abs(res))<1e-6:break
  cap=C.copy();cap[ice]+=M[ice]*(m.CP-m.q70.derivatives(Tn[ice])[1])
  trial=Q-res/(1+K*h*(1/Ca+1/cap));Q=np.minimum(vhi,np.maximum(vlo,trial))
 Tn=ground(m,U+Q,M,C,Tg);air=Ta-Q/Ca;res=Q-K*h*(air-Tn)
 if np.max(abs(res))>2e-6 or np.any(Q*(Ta-Tg)<-1e-8) or np.any((Ta-Tg)*(air-Tn)<-1e-9):raise ValueError('finite heat endpoint unsupported')
 B=A.copy();B[:,0,2]-=Q;Un=U+Q;m.vars(B,g)
 dS=Ca*np.log(air/Ta)+m.ground_entropy(Tn,M,C)-m.ground_entropy(Tg,M,C)
 if np.min(dS)<-1e-7:raise ValueError('finite sensible entropy guard')
 return Un,B,dict(heatTransfer=float(np.sum(abs(Q))),heatSMin=float(dS.min()),heatSGain=float(dS.sum()),heatSNegative=int(np.sum(dS < -1e-7)),heatResidual=float(np.max(abs(res))))

def solve(m,U,A,M,C,g,latent_fraction=1.):
 """Finite saturation-directed donor path with exact entropy-affinity bound.
 A stalled undersaturated/supersaturated state is explicit, not clamped.
 """
 U,A,M,C=(np.asarray(a,dtype=float) for a in (U,A,M,C))
 ss,Ta,Ps,Pi,Pc,*_=m.vars(A,g);c=A[:,0,0];i=A[:,0,1];u=ss[:,1];s=ss[:,0];ta=Ta[:,0]
 Tg=ground(m,U,M,C,np.clip(m.TR+U/C,85,200))
 if np.any(M<0) or np.any(i<=0) or not 1<=g<2:raise ValueError('phase NC/mixture support (positive lower NC, gamma 1..2)')
 lp=np.full_like(Pc,-np.inf);np.log(Pc,out=lp,where=Pc>0);ls=m.q70.log_sat(np.clip(Tg,85.,200.))
 # Outside fit: bare warm surface with Pc<=psat(200) is safely frost-free.
 if np.any(((Tg<85)|(Tg>200))&~((M==0)&(Tg>200)&(lp<=ls))):raise ValueError('unsupported frost/phase temperature')
 residual=lp-ls
 con=(residual>2e-10)&(Tg>=85)&(Tg<=200)
 sub=(residual < -2e-10)&(M>0)
 active=con|sub
 # Condensation carries original gas enthalpy; sublimation uses ground-vapor
 # enthalpy hs(Tg)+L(Tg)=hg(Tg), transferring all finite latent energy from ground.
 if not 0<latent_fraction<=1:raise ValueError("latent fraction support")
 hd=np.zeros_like(Tg);hd[con]=m.q70.hg(ta[con]);hd[sub]=m.q70.hg(Tg[sub]) if latent_fraction==1 else m.q70.hs(Tg[sub])+latent_fraction*m.q70.latent(Tg[sub])
 target=np.zeros_like(Tg);tempLimited=np.zeros_like(active)
 # Actual Q99 condensation path unchanged. Retain its complete complementarity target.
 if np.any(con):
  *_,dm,pe,pm=m.legacy_phase(U[con],A[con],M[con],C[con],g)
  if np.any(dm<0):raise ValueError('condensation target wrong sign')
  target[con]=dm
 # Evaluate affine donor path with actual nonlinear thermal decoder (both directions).
 def state(ix,x):
  Un=U[ix]+x*hd[ix];Mn=M[ix]+x;B=A[ix].copy();B[:,0,0]-=x;B[:,0,2]-=x*hd[ix]
  Tn=ground(m,Un,Mn,C[ix],Tg[ix])
  if np.any(Mn<0) or np.any(B[:,:,:2]<0):raise ValueError('finite phase donor')
  m.vars(B,g);return Un,B,Mn,Tn
 # As amount a increases, Tg decreases (latent energy paid by ground). Gas is
 # warmed/cooled toward Tg0; its T remains in [80,400] by convex mixing.
 # Pc increases as gas mass increases, psat decreases; hence first saturation
 # root on the finite interval is unique. At 85 K use exact supported enthalpy.
 ix=np.flatnonzero(sub)
 if len(ix):
  hs85=m.q70.hs(85.);den=hd[ix]-hs85
  if np.any(den<=0):raise ValueError('latent donor enthalpy order')
  cap=np.maximum(0.,(U[ix]-C[ix]*(85.-m.TR)-M[ix]*hs85)/den)
  # For intermediate latent share, outgoing vapor can carry less sensible
  # energy than the 80 K gas support. Enforce the finite affine gas-H bound
  # before evaluating a trial endpoint, exactly as pure Q99 solid path.
  if latent_fraction<1:
   emin=m.CP*(80.+1e-8-m.TR);dgas=emin-hd[ix]
   room=A[ix,0,2]-emin*s[ix]
   gascap=np.divide(np.maximum(0.,room),dgas,out=np.full_like(room,np.inf),where=dgas>0)
   cap=np.minimum(cap,gascap)

  # Exclude an ulp from a domain-limited endpoint (no heat artificially added).
  bound=np.minimum(M[ix],np.where(cap<M[ix],np.nextafter(cap,0.),cap))
  tempLimited[ix]=cap<M[ix]
  _,B,_,Tn=state(ix,-bound)
  Pn=m.vars(B,g)[4];delta=np.log(np.maximum(Pn,np.finfo(float).tiny))-m.q70.log_sat(np.clip(Tn,85.,200.))
  need=delta>0;target[ix]=-bound
  ids=ix[need];top=bound[need]
  if len(ids):
   lo=np.zeros(len(ids));hi=top.copy()
   for _ in range(40):
    mid=.5*(lo+hi);_,B,_,Tn=state(ids,-mid)
    r=np.log(np.maximum(m.vars(B,g)[4],np.finfo(float).tiny))-m.q70.log_sat(np.clip(Tn,85.,200.))
    lo=np.where(r<=0,mid,lo);hi=np.where(r<=0,hi,mid)
   target[ids]=-lo
 # Affinity oriented toward saturation: initial adverse => explicit blocked.
 ids=np.flatnonzero(active & (abs(target)>1e-14));blocked=np.zeros_like(active);limited=np.zeros_like(active);x=np.zeros_like(Tg)
 if len(ids):
  sign=np.sign(target[ids]);d0=sign*affinity(m,A[ids],Tg[ids],hd[ids],g)
  take=d0>0.;blocked[ids[~take]]=True;ids=ids[take]
  if len(ids):
   sign=np.sign(target[ids]);Un,B,Mn,Tn=state(ids,target[ids]);d1=sign*affinity(m,B,Tn,hd[ids],g)
   interior=d1<0;full=ids[~interior];x[full]=target[full];ids=ids[interior]
   if len(ids):
    limited[ids]=True;sg=np.sign(target[ids]);lo=np.zeros(len(ids));hi=np.ones(len(ids))
    # Concavity gives monotone oriented derivative and unique first zero.
    for _ in range(36):
     mid=.5*(lo+hi);Un,B,Mn,Tn=state(ids,mid*target[ids]);v=sg*affinity(m,B,Tn,hd[ids],g)
     lo=np.where(v>=0,mid,lo);hi=np.where(v>=0,hi,mid)
    x[ids]=lo*target[ids]
 Un,B,Mn,Tn=state(np.arange(len(U)),x)
 dS=S(m,Un,B,Mn,C,Tn,g)-S(m,U,A,M,C,Tg,g)
 if np.min(dS)<-1e-7:raise ValueError('finite donor column entropy guard')
 F=C*(Tn-m.TR);ice=Mn>0
 if np.any(ice):F[ice]+=Mn[ice]*m.q70.hs(Tn[ice])
 err=float(np.max(abs(Un-F)));mass=float(np.max(abs(B[:,0,0]+Mn-c-M)))
 if err>1e-4 or mass>1e-9:raise ValueError('finite actual phase ledger')
 _,_,_,_,Pnew,*_=m.vars(B,g);rnew=np.full_like(Pnew,-np.inf);np.log(Pnew,out=rnew,where=Pnew>0);rnew-=m.q70.log_sat(np.clip(Tn,85,200))
 # Keep directional approach only (no overshoot); bare exhausted allowed.
 if np.any(con&(rnew < -1e-8)) or np.any(sub&(rnew > 1e-8)):raise ValueError('phase path crossed saturation')
 audit=active&(abs(x)>1e-12);unsat=(Mn>0)&(abs(rnew)>1e-8);finite_unsat=unsat&np.isfinite(rnew)
 stats=dict(phaseCandidates=int(active.sum()),phaseMoved=int(audit.sum()),phaseAffinityBlocked=int(blocked.sum()),phaseAffinityLimited=int(limited.sum()),phaseTempLimited=int(tempLimited.sum()),phaseFrostExhausted=int(np.sum(sub&(Mn==0))),phaseUnsaturated=int(unsat.sum()),phaseZeroGasFrost=int(np.sum((Mn>0)&(Pnew==0))),phaseResidualMax=float(np.max(abs(rnew[finite_unsat]))) if np.any(finite_unsat) else 0.,phaseDonorEntropyMin=float(np.min(dS)),phaseDonorEntropyGain=float(dS.sum()),phaseDonorEntropyNegative=int(np.sum(dS<-1e-7)),phaseSublimated=float(np.sum(-x[x<0])),phaseLatentGroundJm2=float(np.sum((-x[x<0])*m.q70.latent(Tg[x<0])*latent_fraction)),phaseCondensed=float(np.sum(x[x>0])))
 return Un,B,Mn,Tn,x,err,mass,stats
