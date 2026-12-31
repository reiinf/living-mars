"""Q134 actual simultaneous parent ice debit and fine+background partition.
Mixed gas-only Q122 contact adapter followed by Q128/Q114 moving transport.
No radiation, no external groundwater/thermal source, no IX.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib
import numpy as np
import gas_contact as gc
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q134_q128',D/'Q-128/model.py');base=importlib.util.module_from_spec(spec);sys.modules[spec.name]=base;spec.loader.exec_module(base)
q122=base.q122;q114=base.q114;atm=base.atm;p=base.p;G,R,CP,OMEGA,CS,CD=base.G,base.R,base.CP,base.OMEGA,base.CS,base.CD;subset=base.subset
sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()

def initialize(case='valles_cold',mixed_lower=True,lowerT=180.,**kw):
 x=base.initialize(case,**kw);q=x['q'].copy();j=x['fp']['parent'];m=x['m'];z=x['z'];q,a=atm.geometry(q,z);before=a['E'][j].copy()
 if mixed_lower:
  # Condition temperature only, retain already finite lower W/air stocks from
  # same Q128/Q110 lineage. Energy change is opening state, not runtime forcing.
  sig=q[j,0,0];W=q[j,0,5];D0=sig-W;u=a['u'][j,0];f=q[j,:,0].sum()/sig
  if not p.Tmin<=lowerT<273.15:raise ValueError('stable ice scenario')
  V=float(atm.th.th.sat_v(np.array([lowerT]),np.array([sig*f]),np.array([W*f]),p,'ice')[0]/f)
  q[j,0,6]=V;q[j,0,7]=0.;q[j,0,4]=CP*D0*lowerT+V*atm.th.phase_enthalpy(lowerT,'vapour',p)+(W-V)*atm.th.phase_enthalpy(lowerT,'ice',p)+.5*sig*np.dot(u,u)
 q,a=atm.geometry(q,z);x['q']=q;x['mixedLower']=mixed_lower;x['openingLowerEnergyDeltaJ']=float((a['E'][j]-before).sum()*m.area[j]);x['openingLowerCloudKg']=float(atm.constituent(q)[j,0,2]*m.area[j]);return x

def deposit_fine(T,I,L,C,fp,parcel_ice,hice_ke,zparent,relative_j,radius,xyz_parent,omega):
 """Apply one actual donor's uniform fine share to finite Q80 ground phase.
 h_i+KE travels from parent, with conservative bed datum difference; no
 thermal injection outside this packet. Q80 pure phase redistributes ice/liquid.
 """
 A=fp['A'];z=fp['z'];xyz=q122.fineXYZ(fp);rp2=radius**2*np.sum(xyz_parent[:2]**2);rf2=radius**2*np.sum(xyz[...,:2]**2,axis=-1)
 dM=parcel_ice*A;dH=hice_ke*A;mass=I+L+dM;E0=q122.solidH(T,I,L,C,A);deltaE=dH+G*(zparent-z)*dM;E1=E0+deltaE;To=T.copy();Io=I.copy();Lo=L.copy()
 for idx in np.ndindex(A.shape):
  if dM[idx]>0:
   t,l,h,pe,e=q122.q86.q80.phase(float(mass[idx]),float(E1[idx]),float(C[idx]),float(A[idx]),G)
   To[idx]=t;Lo[idx]=l;Io[idx]=mass[idx]-l
 final=q122.solidH(To,Io,Lo,C,A);landPE=G*z*dM;packetParentE=dH+G*zparent*dM
 extraJ=relative_j*A+omega*(rp2-rf2)*dM
 # All deposited energy is in finite fine solid/liquid/substrate heat; no
 # additional dissipation or geometric heat bank injected; relative KE folded.
 res=(final-E0)+landPE-packetParentE
 tol=64*(np.spacing(np.abs(E1))+C*np.spacing(np.abs(To)))+1e-6
 if np.any(abs(res)>tol) or np.any(abs(Io+Lo-mass)>1e-9):raise ArithmeticError('finite fine settlement ledger')
 return To,Io,Lo,extraJ,dict(fineDepositKg=dM,fineDonorHplusKEJ=dH,fineDeltaThermalJ=deltaE,fineDatumJ=G*(zparent-z)*dM,fineEnergyResidualJ=res,fineExtraAngularJ=extraJ,fineGroundMassAngular=omega*rf2*dM,fineParentAbsoluteAngular=omega*rp2*dM+relative_j*A,fineActualThermalDeltaJ=final-E0)

def ground_split(q,s,T,I,L,x,dt,k,r,settle,omega,fine_settle=True):
 z,m,fp,C=x['z'],x['m'],x['fp'],x['C'];j=fp['parent'];bg=x['bg'];A=m.area
 q,a=atm.geometry(q,z);Iair=atm.constituent(q)[j,0,2];active=(atm.constituent(q)[:,0,2]>0)&settle;rates,vel,kn,re=q114.drag_rate(a,0,r,active);rate=float(rates[j]);frac=-math.expm1(-rate*dt)
 if not fine_settle or Iair*frac==0:
  out,ss,flow,meta=base.actual_ground(q,s,z,m,dt,k,r,settle,omega,j,bg)
  fine={key:np.zeros_like(T)for key in ('fineDepositKg','fineDonorHplusKEJ','fineDeltaThermalJ','fineDatumJ','fineEnergyResidualJ','fineExtraAngularJ','fineGroundMassAngular','fineParentAbsoluteAngular','fineActualThermalDeltaJ')}
  fine['fineRelativeMomentum']=np.zeros((*T.shape,3))
  meta.update(fineRelativeMomentumPacket=[0.,0.,0.],fineActualIceKg=0.,fullParentIceDebitKg=float(meta['backgroundActualIceKg']),fineRemapJ=0.,fineThermalJ=0.,fineEnergyResidualMaxJ=0.,fineEnabled=fine_settle,simultaneous=False)
  return out,ss,T.copy(),I.copy(),L.copy(),0.,flow,fine,meta
 if q[j,0,7]>1e-14:raise ValueError('liquid settling unsupported')
 # Actual Q114 ground exchange outside parent unchanged. At parent perform ONE
 # actual Q45 pure settling debit at full rate, k=0. Temporary surface only
 # holds the actual packet, and does not undergo vapour exchange. Then partition
 # the actual donor packet between disjoint background and fine.
 ids=np.flatnonzero(np.arange(m.n)!=j);ro,so,_,fo=q114.ground_exchange(q[ids],s[ids],z[ids],subset(m,ids),dt,k,r,settle,omega,p)
 pp=q114.col.q55.layer_params(q[j],p)[0];mj=subset(m,[j]);rj,temp_s,fj=q114.ground.exchange(q[j,:1],s[j:j+1],mj,pp,dt,CS*bg,CD*bg,0.,rate)
 packet=float(fj['ice_settled'][0]);hpacket=float(fj['condensate_energy'][0]);ang=float(temp_s[0,3]-s[j,3]);mom=(q[j,0,1:4]-rj[0,1:4]);# actual relative m
 if packet<0 or abs(packet-Iair*frac)>1e-12 or fj['liquid_settled'][0]!=0 or fj['deposited'][0]!=0 or fj['evaporated'][0]!=0:raise ArithmeticError('actual unique ice debit')
 # Joint shares are all calculated from SAME opening donor, not sequential
 # recomputation on reduced I. Use exact same fine cell area measure Q116.
 fineFrac=fp['A'].sum()/A[j]
 if abs(fineFrac+bg-1)>2e-15:raise ArithmeticError('complement area')
 Ts,Is,Ls,dJ,detail=deposit_fine(T,I,L,C,fp,packet,hpacket,z[j],ang,m.radius,m.xyz[j],omega)
 bgS=s[j:j+1].copy();bgS[0,0]+=packet*bg;bgS[0,1]+=hpacket*bg;bgS[0,3]+=ang*bg
 # No second settling: background vapour exchange only, actual Q45 after
 # complete ice debit, with subset effective capacity and k*complement.
 qafter=q.copy();qafter[j,0]=rj[0];qafter,_=atm.geometry(qafter,z)
 pp2=q114.col.q55.layer_params(qafter[j],p)[0];r2,s2,f2=q114.ground.exchange(qafter[j,:1],bgS,mj,pp2,dt,CS*bg,CD*bg,k*bg,0.)
 out=qafter.copy();ss=s.copy();out[ids]=ro;ss[ids]=so;out[j,0]=r2[0];ss[j]=s2[0];out,_=atm.geometry(out,z)
 flow={key:np.zeros_like(vv,shape=(m.n,*vv.shape[1:]))for key,vv in fo.items()}
 for key,vv in fo.items():flow[key][ids]=vv
 for key,vv in f2.items():flow[key][j]=vv[0]
 flow['ice_settled'][j]=packet*bg;flow['condensate_energy'][j]=hpacket*bg;flow['groundAngular'][j]=ss[j,3]-s[j,3];flow['groundMomentum'][j]=mom*bg+(qafter[j,0,1:4]-r2[0,1:4]);flow['settleRate'][j]=-math.log1p(-frac*bg)/dt;flow['settleV'][j]=vel[j];flow['settleKn'][j]=kn[j];flow['settleRe'][j]=re[j];flow['groundActive'][j]=1.
 fineMomentum=fp['A'][...,None]*mom;bgMomentum=mom*bg*A[j];totalMomentum=mom*A[j];momentumResidual=fineMomentum.sum(axis=(0,1))+bgMomentum-totalMomentum
 if np.max(abs(momentumResidual))>1e-8*max(1.,np.max(abs(totalMomentum))):raise ArithmeticError('finite relative momentum split')
 detail['fineRelativeMomentum']=fineMomentum
 fineKg=float(detail['fineDepositKg'].sum(dtype=np.longdouble));bgKg=packet*bg*A[j];totalKg=packet*A[j];
 if abs(fineKg+bgKg-totalKg)>1e-8*max(1.,totalKg):raise ArithmeticError('double or missing fine deposit')
 # Compare one actual debit, the two distinct recipient ledgers and actual
 # full local Q114+fine book. Surface fine extra relative J explicit.
 B0=base.book(q,s,z,m,T,I,L,C,fp,omega);B1=base.book(out,ss,z,m,Ts,Is,Ls,C,fp,omega,0.,float(dJ.sum(dtype=np.longdouble)));res=B1-B0
 norm=np.array([max(1.,abs(B0[0])),max(1.,abs(B0[1])),max(1.,abs(B0[2])),max(1.,abs(B0[0])*m.radius*400.)],np.longdouble);rel=np.asarray(abs(res)/norm,float)
 if max(rel)>2e-11:raise ArithmeticError('combined fine and background ground exchange')
 meta=dict(parentDrag=rate,backgroundDrag=flow['settleRate'][j],fineEnabled=True,simultaneous=True,fullParentIceDebitKg=totalKg,backgroundExpectedIceKg=packet*bg*A[j],backgroundActualIceKg=bgKg,potentialFineIceKg=packet*fineFrac*A[j],fineActualIceKg=fineKg,fineRemapJ=float(dJ.sum(dtype=np.longdouble)),fineThermalJ=float(detail['fineDeltaThermalJ'].sum(dtype=np.longdouble)),fineDatumJ=float(detail['fineDatumJ'].sum(dtype=np.longdouble)),fineEnergyResidualMaxJ=float(abs(detail['fineEnergyResidualJ']).max()),actualIcePacketHplusKE_J=hpacket*A[j],actualRelativeAngularPacket=ang*A[j],actualRelativeMomentumPacket=(mom*A[j]).tolist(),fineRelativeMomentumPacket=fineMomentum.sum(axis=(0,1)).tolist(),backgroundRelativeMomentumPacket=bgMomentum.tolist(),momentumSplitResidual=momentumResidual.tolist(),localResidual=np.asarray(res,float).tolist(),localRelative=rel.tolist())
 detail.update(parentRawSettledQ=rj,parentRawSettledSurface=temp_s,parentBGSplit=bgS,parentQAfterSettle=qafter,backgroundVapourOutQ=r2,backgroundVapourOutS=s2)
 return out,ss,Ts,Is,Ls,float(dJ.sum(dtype=np.longdouble)),flow,detail,meta

def step(q,s,T,I,L,x,dt,contact_on,access,K,k,r,omega,extraE=0.,extraJ=0.,fall=True,settle=True,fine_settle=True):
 z,m,fp,C=x['z'],x['m'],x['fp'],x['C'];j=fp['parent'];A=m.area;B0=base.book(q,s,z,m,T,I,L,C,fp,omega,extraE,extraJ)
 qh,Tn,In,Ln,cr,ar=gc.gas_step(q,z,m,fp,T,I,L,C,dt=dt,contact_on=contact_on,access=access,omega=omega)
 qrep,hd=gc.atm.step(ar['parent_q1'],z,m,dt,omega);qrep,_=gc.atm.geometry(qrep,z)
 if not np.array_equal(qh,qrep):raise ArithmeticError('actual Q108 replay')
 terrain=np.longdouble(dt)*np.sum(hd['St'],dtype=np.longdouble);extraE+=cr['relativeKEtoGroundJ'];extraJ+=cr['angularGroundRelative'];Bh=base.book(qh,s,z,m,Tn,In,Ln,C,fp,omega,extraE,extraJ)
 qm,lm,fm=q114.vertical_mix(qh,z,m,dt,K,omega,p);qf,lf,ff=q114.vertical_fall(qm,z,m,dt,r,omega,fall,p);qg,sg,Ts,Is,Ls,jadd,fg,fine,gmeta=ground_split(qf,s,Tn,In,Ln,x,dt,k,r,settle,omega,fine_settle);extraJ+=jadd
 B1=base.book(qg,sg,z,m,Ts,Is,Ls,C,fp,omega,extraE,extraJ);whole=B1-B0;whole[3]-=terrain;norm=np.array([max(1.,abs(B0[0])),max(1.,abs(B0[1])),max(1.,abs(B0[2])),max(1.,abs(B0[0])*m.radius*400.)],np.longdouble);rel=np.asarray(abs(whole)/norm,float)
 if max(rel)>2e-11:raise ArithmeticError(('combined balance',rel))
 arrays=dict(**{'contact_'+key:v for key,v in ar.items()},q_h=qh,q_mix=qm,q_fall=qf,q_final=qg,s0=s,s1=sg,T1=Ts,I1=Is,L1=Ls,TContact=Tn,IContact=In,LContact=Ln,book0=np.asarray(B0,float),bookH=np.asarray(Bh,float),book1=np.asarray(B1,float),terrain=np.array([float(terrain)]),regionExtraEJ=np.array([extraE,extraJ]),**{'mix_'+key:v for key,v in fm.items()},**{'fall_'+key:v for key,v in ff.items()},**{'ground_'+key:v for key,v in fg.items()},**{'fine_'+key:v for key,v in fine.items()})
 res=dict(contact=cr,ground=gmeta,terrainTorque=float(terrain),wholeResidual=np.asarray(whole,float).tolist(),wholeRelative=rel.tolist(),parentMixMassKg=float(fm['mixMass'][j]*A[j]),parentFallKg=float(ff['fallMass'][j]*A[j]),parentGroundIceKg=float(fg['ice_settled'][j]*A[j]),parentGroundEvapKg=float(fg['evaporated'][j]*A[j]),parentGroundDepKg=float(fg['deposited'][j]*A[j]),globalGroundIceKg=float(A@fg['ice_settled']),surfaceWaterKg=float(A@sg[:,0]),fineWaterKg=float((Is+Ls).sum()),airWaterKg=float(A@qg[:,:,5].sum(axis=1)))
 return qg,sg,Ts,Is,Ls,extraE,extraJ,res,arrays
