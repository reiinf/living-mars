"""Q122 exact research gas contact algebra, with one explicit mixed donor adapter.
Suspended ice remains in atmospheric conservative q8; only vapour escrow drawn.
No liquid aerosols. Actual Q122 contact phase and Q108 reused directly.
Original algorithm Q122/model.py unchanged; dry/all-vapour parity verified."""
from pathlib import Path
import sys,importlib.util,math
import numpy as np
D=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('q134_q122',D/'Q-122/model.py');q122=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q122;spec.loader.exec_module(q122)
q116=q122.q116;atm=q122.atm;G,R,CP,RV,OMEGA=q122.G,q122.R,q122.CP,q122.RV,q122.OMEGA
contact=q122.contact;solidH=q122.solidH;fineXYZ=q122.fineXYZ

def gas_step(q,z,m,fp,T,I,L,C,dt=30.,contact_on=True,access=True,omega=OMEGA):
 """Contact substep then actual atmosphere horizontal. Region location exact
 but atmospheric transport point parent centroid; remap angular term explicit.
 """
 j=fp['parent'];A=fp['A'];za=fp['z'];q,a=atm.geometry(q,z);Ta=float(a['T'][j,0]);u=a['u'][j,0];pressure=float(a['Pb'][j]);sig=q[j,0,0];W=q[j,0,5];d=sig-W
 Vgas=q[j,0,6];Iair=W-Vgas-q[j,0,7]
 if q[j,0,7]>1e-14:raise ValueError('liquid donor unsupported')
 if Iair < -1e-13:raise ValueError('invalid suspended ice')
 vol=A*.1;dry=vol*pressure/(Ta*(R+RV*Vgas/d));v0=dry*Vgas/d
 if float(np.sum(dry))>d*m.area[j]*.002 or float(np.sum(v0))>Vgas*m.area[j]+1e-12:raise ValueError('finite parent gas donor')
 xyz=fineXYZ(fp);rp2=m.radius**2*np.sum(m.xyz[j,:2]**2);rf2=m.radius**2*np.sum(xyz[...,:2]**2,axis=-1);K=.5*np.dot(u,u);relJ=m.radius*np.cross(m.xyz[j],u)[2]
 out={k:np.zeros_like(A)for k in ('T','V','I','L','VgFinal','pressureFinal','pWork','dUg','dHg','ground0','ground1','phaseResidual','energyResidual','PVResidual')}
 for i in np.ndindex(A.shape):
  if contact_on:r=contact(T[i],I[i],L[i],C[i],A[i],Ta,dry[i],v0[i],vol[i],pressure,access)
  else:r=dict(T=T[i],V=v0[i],I=I[i],L=L[i],VgFinal=vol[i],pressureFinal=pressure,pWork=0.,dUg=0.,dHg=0.,ground0=solidH(T[i],I[i],L[i],C[i],A[i]),ground1=solidH(T[i],I[i],L[i],C[i],A[i]),phaseResidual=0.,energyResidual=0.,PVResidual=0.)
  for k,v in r.items():out[k][i]=v
 dm=out['V']-v0;negative=np.minimum(dm,0.);dSigma=float(np.sum(dm,dtype=np.longdouble));dH=float(np.sum(out['dHg']+G*(za-z[j])*dm+negative*K,dtype=np.longdouble));dp=np.sum(negative,dtype=np.longdouble)*u
 # Atmospheric H+K inclusive update; phase projection and actual paired work.
 q1=q.copy();q1[j,0,0]+=dSigma/m.area[j];q1[j,0,5]+=dSigma/m.area[j];q1[j,0,6]+=dSigma/m.area[j];q1[j,0,1:4]+=np.asarray(dp,float)/m.area[j];q1[j,0,4]+=dH/m.area[j];rawI=q1[j,0,5]-q1[j,0,6]-q1[j,0,7];rawIceResidual=(rawI-Iair)*m.area[j];rawIceBound=4*(np.spacing(abs(W))+np.spacing(abs(Vgas))+np.spacing(abs(q1[j,0,5]))+np.spacing(abs(q1[j,0,6])))*m.area[j]
 if abs(rawIceResidual)>rawIceBound+1e-12:raise ArithmeticError('suspended ice changed before projection')
 q1,b=atm.geometry(q1,z)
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
 r.update(donorSuspendedIceKg=float(Iair*m.area[j]),donorVapourKg=float(Vgas*m.area[j]),retainedSuspendedBeforeProjectionKg=float(rawI*m.area[j]),preProjectionIceResidualKg=float(rawIceResidual),preProjectionIceULPboundKg=float(rawIceBound),postProjectionSuspendedKg=float((q1[j,0,5]-q1[j,0,6]-q1[j,0,7])*m.area[j]))
 return q2,out['T'],out['I'],out['L'],r,out
