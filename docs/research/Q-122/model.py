"""Q122 pressure-escrow contact of actual Q116 crop and moving Q108 parent.
Conditional finite isobaric contact equilibria, not resolved flow/kinetics.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent; D=P.parent
spec=importlib.util.spec_from_file_location('q122_q116',D/'Q-116/model.py');q116=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q116;spec.loader.exec_module(q116)
atm=q116.atm;q86=q116.q86;G,R,CP,RV,TM,CV=q116.G,q116.R,q116.CP,q116.RV,q116.TM,q116.CV;OMEGA=atm.OMEGA
sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()

def hv(T):return q86.uv(T)+RV*T

def solidH(T,I,L,C,A):
 return I*np.interp(T,q86.q51.TICE,q86.q51.HICE)+L*np.interp(T,q86.q51.TLIQ,q86.q51.HLIQ)+C*(T-TM)+.5*G*L*L/(1000*A)

def gasU(T,Md,V):return Md*CV*(T-TM)+V*q86.uv(T)

def gasH(T,Md,V):return Md*CP*T+V*hv(T)

def contact(Tg,I,L,C,A,Ta,Md,V0,Vg0,pressure,access=True):
 """Finite pure phase at constant total pressure, actual Q86 constrained solve.
 Opening T_g and T_a may differ; isolated contact + piston work, condensed
 volume neglected. Solves total H=ground H+gas U+pV; identical Q86 phase at
 final rigid volume and exact U0-p(Vf-V0). No prescribed evaporation rate.
 """
 W=I+L+V0; E0=solidH(Tg,I,L,C,A)+gasU(Ta,Md,V0); H0=E0+pressure*Vg0
 if abs((Md*R+V0*RV)*Ta-pressure*Vg0)>1e-7*max(1.,pressure*Vg0):raise ValueError('opening gas pressure mismatch')
 if not(155<=Tg<=310 and 155<=Ta<=310 and Md>0 and Vg0>0 and pressure>0 and W>=0 and min(I,L)>=0 and C>0 and A>0):raise ValueError('finite contact guard')
 def vapor(T):
  if not access:return V0
  ps=q86.psat(T)
  return W if ps>=pressure else min(W,Md*R/RV*ps/(pressure-ps))
 def candidate(T,melt=False):
  v=vapor(T); c=W-v;l=c if T>TM or (T==TM and melt) else 0.;i=c-l
  vol=(Md*R+v*RV)*T/pressure
  H=solidH(T,i,l,C,A)+gasU(T,Md,v)+pressure*vol
  return H,v,i,l,vol
 hi=candidate(TM,True)[0];lo=candidate(TM,False)[0]
 if lo<=H0<=hi and hi>lo:
  # At melting point solve depth-enthalpy term for bounded liquid.
  T=TM;v=vapor(T);vF=(Md*R+v*RV)*T/pressure;w=W-v
  f=lambda ll:solidH(T,w-ll,ll,C,A)+gasU(T,Md,v)+pressure*vF-H0
  lf=brentq(f,0,w,xtol=1e-13);ii=w-lf
 else:
  ta,tb=(155.,TM) if H0<lo else (TM,310.)
  warm=H0>hi
  def residual(t):return candidate(t,warm)[0]-H0
  if residual(ta)>0 or residual(tb)<0:raise ValueError('conditional isobaric phase outside Q86 range')
  T=brentq(residual,ta,tb,xtol=5e-13);_,v,ii,lf,vF=candidate(T,warm)
 # Actual Q86 equilibrium verification at endpoint with pressure-work debit.
 pwork=pressure*(vF-Vg0);E=E0-pwork
 tt,vv,ic,ll,*_=q86.phase(W,E,C,A,vF,Md,V0,access,G)
 if max(abs(tt-T),abs(vv-v),abs(ic-ii),abs(ll-lf))>2e-6:raise ArithmeticError('actual Q86 isobaric endpoint mismatch')
 sg0=solidH(Tg,I,L,C,A);sg1=solidH(tt,ic,ll,C,A)
 dgU=gasU(tt,Md,vv)-gasU(Ta,Md,V0);dgH=gasH(tt,Md,vv)-gasH(Ta,Md,V0)
 # Q86 rigid U and common enthalpy from two independent state functions.
 tol=32*(abs(np.spacing(E0))+C*abs(np.spacing(tt)))+1e-3
 if abs((sg1-sg0)+dgU+pwork)>tol or abs(dgH-dgU-pwork)>1e-3:raise ArithmeticError(('finite piston contact ledger', (sg1-sg0)+dgU+pwork, dgH-dgU-pwork,tol))
 return dict(T=tt,V=vv,I=ic,L=ll,VgFinal=vF,pressureFinal=(Md*R+vv*RV)*tt/vF,pWork=pwork,dUg=dgU,dHg=dgH,ground0=sg0,ground1=sg1,phaseResidual=max(abs(tt-T),abs(vv-v),abs(ic-ii),abs(ll-lf)),energyResidual=(sg1-sg0)+dgU+pwork,PVResidual=dgH-dgU-pwork)

def fineXYZ(fp):
 b=fp['bounds'];w=fp['A'].shape[0];lat=np.radians(b['north']-(np.arange(w)+.5)*(b['north']-b['south'])/w);lon=np.radians(b['west']+(np.arange(w)+.5)*(b['east']-b['west'])/w)
 lt,ln=np.meshgrid(lat,lon,indexing='ij');return np.stack((np.cos(lt)*np.cos(ln),np.cos(lt)*np.sin(ln),np.sin(lt)),axis=-1)

def opening(case,n=320,group=1,seed_fraction=0.,Tg=None,wind_ms=None):
 """Read exact previous Q116 end; optional independently conditioned opening
 vapour redistributed from the *same* remaining Q110 stock. Not causal heat.
 """
 file=D/'Q-116'/f'{case}.npz';old=np.load(file,allow_pickle=False)
 fp=q116.footprint('valles',group=group,n=n);j=fp['parent'];z=old['parent_z'].copy();m=fp['m'];q=old['parent_q2'].copy();assert np.array_equal(fp['A'],old['A']) and np.array_equal(fp['z'],old['z']) and np.array_equal(m.area,old['parent_area'])
 I,L,T,C=[old[k].copy() for k in ('I','remainingSurfaceL','Tf','substrateC')];bank=old['parentGroundBankRemaining'].copy();bank0=old['parentGroundBankInitial'].copy()
 q,a=atm.geometry(q,z); seed=float(bank[j]*seed_fraction) if seed_fraction else 0.;dH=0.
 # Same lineage from inactive bookkeeping stock only; explicit preconditioned
 # vapour of parent Ta, co-moving, no post-start heat or mass grant.
 if seed>0:
  if not 0<seed_fraction<=.1:raise ValueError('conditional opening fraction')
  sig=seed/m.area[j];u=a['u'][j,0];dH=sig*(hv(a['T'][j,0])+.5*np.dot(u,u));q[j,0,0]+=sig;q[j,0,5]+=sig;q[j,0,6]+=sig;q[j,0,1:4]+=sig*u;q[j,0,4]+=dH;bank[j]-=seed;q,a=atm.geometry(q,z)
  if q[j,0,5]!=q[j,0,6] or q[j,0,7]!=0:raise ValueError('conditioned vapour not stable')
 # Distinct holdout with an explicitly initialized tangential wind. Changes
 # only opening kinetic energy/momentum, not an unexplained action at runtime.
 windEnergy=0.
 if wind_ms is not None:
  if not math.isfinite(wind_ms) or abs(wind_ms)>20:raise ValueError('bounded initial wind')
  e=np.array([-m.xyz[j,1],m.xyz[j,0],0.]);e/=np.linalg.norm(e);uo=a['u'][j,0];un=wind_ms*e;sig=q[j,0,0];delta=.5*sig*(np.dot(un,un)-np.dot(uo,uo));q[j,0,1:4]=sig*un;q[j,0,4]+=delta;windEnergy=float(delta*m.area[j]);q,a=atm.geometry(q,z)
 groundBefore=solidH(T,I,L,C,fp['A'])
 if Tg is not None:
  if np.any(L>0.) and Tg<TM:raise ValueError('cold reconditioning must start solid')
  T=np.full_like(T,Tg)
 # Immobile pore/source and prior dissipation held unchanged, exactly one stock.
 inactive=float(old['parentGroundReturnedPhaseMass'][j,2:].sum());fixedGroundEnergy=float(old['parentGroundActiveEnergyJ'][1]-np.sum(groundBefore+G*fp['z']*(I+L),dtype=np.longdouble))
 return dict(fp=fp,q=q,z=z,m=m,I=I,L=L,T=T,C=C,bank=bank,bank0=bank0,initialVaporSeedKg=seed,initialVaporSeedH_J=dH*m.area[j],openingWindEnergyDeltaJ=windEnergy,conditioningGroundDeltaJ=float(np.sum(solidH(T,I,L,C,fp['A'])-groundBefore,dtype=np.longdouble)),inactive=inactive,fixedGroundEnergy=fixedGroundEnergy,sourceSHA=sha(file),openingMassRounding=float((np.longdouble(bank[j])-np.longdouble(old['parentGroundBankRemaining'][j]))+np.longdouble(seed)))

def step(q,z,m,fp,T,I,L,C,dt=30.,contact_on=True,access=True,omega=OMEGA):
 """Contact substep then actual atmosphere horizontal. Region location exact
 but atmospheric transport point parent centroid; remap angular term explicit.
 """
 j=fp['parent'];A=fp['A'];za=fp['z'];q,a=atm.geometry(q,z);Ta=float(a['T'][j,0]);u=a['u'][j,0];pressure=float(a['Pb'][j]);sig=q[j,0,0];W=q[j,0,5];d=sig-W
 if abs(W-q[j,0,6])>1e-14 or q[j,0,7]>1e-14:raise ValueError('contact donor mixed condensate unsupported')
 vol=A*.1;dry=vol*pressure/(Ta*(R+RV*W/d));v0=dry*W/d
 if float(np.sum(dry))>d*m.area[j]*.002 or float(np.sum(v0))>W*m.area[j]+1e-12:raise ValueError('finite parent gas donor')
 xyz=fineXYZ(fp);rp2=m.radius**2*np.sum(m.xyz[j,:2]**2);rf2=m.radius**2*np.sum(xyz[...,:2]**2,axis=-1);K=.5*np.dot(u,u);relJ=m.radius*np.cross(m.xyz[j],u)[2]
 out={k:np.zeros_like(A)for k in ('T','V','I','L','VgFinal','pressureFinal','pWork','dUg','dHg','ground0','ground1','phaseResidual','energyResidual','PVResidual')}
 for i in np.ndindex(A.shape):
  if contact_on:r=contact(T[i],I[i],L[i],C[i],A[i],Ta,dry[i],v0[i],vol[i],pressure,access)
  else:r=dict(T=T[i],V=v0[i],I=I[i],L=L[i],VgFinal=vol[i],pressureFinal=pressure,pWork=0.,dUg=0.,dHg=0.,ground0=solidH(T[i],I[i],L[i],C[i],A[i]),ground1=solidH(T[i],I[i],L[i],C[i],A[i]),phaseResidual=0.,energyResidual=0.,PVResidual=0.)
  for k,v in r.items():out[k][i]=v
 dm=out['V']-v0;negative=np.minimum(dm,0.);dSigma=float(np.sum(dm,dtype=np.longdouble));dH=float(np.sum(out['dHg']+G*(za-z[j])*dm+negative*K,dtype=np.longdouble));dp=np.sum(negative,dtype=np.longdouble)*u
 # Atmospheric H+K inclusive update; phase projection and actual paired work.
 q1=q.copy();q1[j,0,0]+=dSigma/m.area[j];q1[j,0,5]+=dSigma/m.area[j];q1[j,0,6]+=dSigma/m.area[j];q1[j,0,1:4]+=np.asarray(dp,float)/m.area[j];q1[j,0,4]+=dH/m.area[j];q1,b=atm.geometry(q1,z)
 # Ground receives condensate relative KE (separate non-reused dissipation),
 # rotational remapping torque (explicit J book, not a physical force law).
 dJg=omega*(rf2-rp2)*dm-negative*relJ;dJair=omega*rp2*dm+negative*relJ;dJgroundMass=-omega*rf2*dm
 dDiss=-negative*K
 dGround=float(np.sum(out['ground1']-out['ground0']-G*za*dm+dDiss,dtype=np.longdouble));analyticAir=float(np.sum(out['dHg']+G*za*dm+negative*K,dtype=np.longdouble))
 dPair=(b['Pi'][j]*b['h'][j]-a['Pi'][j]*a['h'][j])*m.area[j];work=.5*(b['Pi'][j]+a['Pi'][j])*(b['h'][j]-a['h'][j])*m.area[j];phi=.5*(b['h'][j]+a['h'][j])*(b['Pi'][j]-a['Pi'][j])*m.area[j];dLayer=(b['E'][j]-a['E'][j])*m.area[j];j0=q116.atm.q84.Jdensity(m,a['s'],a['u'],omega)[j];j1=q116.atm.q84.Jdensity(m,b['s'],b['u'],omega)[j];dJ=j1-j0;actualJ=float(dJ.sum(dtype=np.longdouble)*m.area[j]);actualMass=(q1[j,0,0]-q[j,0,0])*m.area[j];actualW=(q1[j,0,5]-q[j,0,5])*m.area[j];actualE=float(sum(dLayer))
 q2,hd=atm.step(q1,z,m,dt,omega);q2,c=atm.geometry(q2,z)
 if abs(dGround+analyticAir)>2.:raise ArithmeticError('conditional contact energy not conserved')
 if abs(float(np.sum(dJg+dJair+dJgroundMass,dtype=np.longdouble)))>.1:raise ArithmeticError('angular exchange ledger')
 out.update(A=A,zfine=za,xyzfine=xyz,v0=v0,Md=dry,Vg0=vol,dm=dm,JgroundRelative=dJg,JgroundMass=dJgroundMass,Jair=dJair,relativeMomentum=negative[...,None]*u,dissipation=dDiss,groundI0=I,groundL0=L,groundT0=T,groundCapacity=C,parent_q0=q,parent_q1=q1,parent_q2=q2,parent_E0=a['E'],parent_E1=b['E'],parent_E2=c['E'],parent_Pb0=a['Pb'],parent_Pb1=b['Pb'],parent_h0=a['h'],parent_h1=b['h'],parent_Pi0=a['Pi'],parent_Pi1=b['Pi'],horizontalFlux=hd['Fspecies'],parentArea=m.area,parent_z=z)
 totalWaterBefore=float(np.sum(m.area[:,None].astype(np.longdouble)*q[:,:,5],dtype=np.longdouble));totalWaterAfter=float(np.sum(m.area[:,None].astype(np.longdouble)*q2[:,:,5],dtype=np.longdouble));waterRounding=(totalWaterAfter-totalWaterBefore)-dSigma
 maxPressureMismatch=float(np.max(abs(out['pressureFinal']-pressure)));pressureShift=b['Pb'][j]-pressure
 r=dict(contact_on=contact_on,access=access,parent=j,pressurePa=pressure,parentPressureShiftPa=float(pressureShift),parcelPressureFinalMismatchPa=maxPressureMismatch,dryEscrowKg=float(dry.sum()),vaporEscrowKg=float(v0.sum()),netVaporKg=dSigma,evaporatedKg=float(np.maximum(dm,0).sum()),condensedKg=float(-negative.sum()),pistonWorkJ=float(out['pWork'].sum(dtype=np.longdouble)),gasInternalDeltaJ=float(out['dUg'].sum(dtype=np.longdouble)),gasEnthalpyDeltaJ=float(out['dHg'].sum(dtype=np.longdouble)),parentHplusKDeltaJ=dH,groundEnergyDeltaJ=dGround,analyticAirEnergyDeltaJ=analyticAir,analyticEnergyResidualJ=dGround+analyticAir,actualAirEnergyDeltaJ=actualE,representedEnergyResidualJ=actualE+dGround,representedEnergyULPboundJ=float(4*(np.sum(np.spacing(np.abs(a['E'][j])))+np.sum(np.spacing(np.abs(b['E'][j])))+np.spacing(abs(q[j,0,4])))*m.area[j]),relativeKEtoGroundJ=float(dDiss.sum()),angularGroundRelative=float(dJg.sum(dtype=np.longdouble)),angularGroundMass=float(dJgroundMass.sum(dtype=np.longdouble)),analyticAirJ=float(dJair.sum(dtype=np.longdouble)),actualAirJ=actualJ,representedJResidual=actualJ+float(np.sum(dJg+dJgroundMass,dtype=np.longdouble)),representedJULPbound=float(4*(np.sum(np.spacing(np.abs(j0)))+np.sum(np.spacing(np.abs(j1)))+abs(omega)*rp2*np.spacing(sig))*m.area[j]),representedSigmaMassDeltaKg=float(actualMass),representedSigmaULPboundKg=float(4*np.spacing(sig)*m.area[j]),actualTrackedWdeltaKg=float(actualW),waterHorizontalResidualKg=waterRounding,workJ=work,phiJ=phi,workProductResidualJ=float(dPair-work-phi),workProductULPboundJ=float(4*(np.spacing(abs(b['Pi'][j]*b['h'][j]))+np.spacing(abs(a['Pi'][j]*a['h'][j])))*m.area[j]),waterAirBeforeKg=totalWaterBefore,waterAirAfterKg=totalWaterAfter,heldGroundWaterBeforeKg=float((I+L).sum(dtype=np.longdouble)),heldGroundWaterAfterKg=float((out['I']+out['L']).sum(dtype=np.longdouble)),horizontalEnergyRel=float(np.sum(m.area[:,None].astype(np.longdouble)*(c['E']-b['E']),dtype=np.longdouble)/np.sum(m.area[:,None].astype(np.longdouble)*b['E'],dtype=np.longdouble)),maxLocalPhaseResidual=float(out['phaseResidual'].max()),maxLocalEnergyResidualJ=float(abs(out['energyResidual']).max()),maxLocalPVResidualJ=float(abs(out['PVResidual']).max()))
 # No post-hoc corrections: compare actual differences to explicitly represented ULP.
 if abs(r['representedEnergyResidualJ'])>r['representedEnergyULPboundJ'] or abs(r['representedJResidual'])>r['representedJULPbound'] or abs(r['representedSigmaMassDeltaKg']-r['netVaporKg'])>r['representedSigmaULPboundKg'] or abs(r['workProductResidualJ'])>r['workProductULPboundJ']+1e-8:raise ArithmeticError('parent finite representation guard')
 if abs(r['parentPressureShiftPa']-G*dSigma/m.area[j])>5e-12 or maxPressureMismatch>1e-8:raise ArithmeticError('finite pressure consistency')
 if abs((r['heldGroundWaterAfterKg']-r['heldGroundWaterBeforeKg'])+dSigma)>1e-7:raise ArithmeticError('fine water ledger')
 if abs(waterRounding)>1e-7+2e-15*totalWaterBefore:raise ArithmeticError('horizontal water ledger')
 return q2,out['T'],out['I'],out['L'],r,out
