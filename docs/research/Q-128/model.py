"""Actual Q122 regional contact/H + actual Q114 vertical and ground transport.
One GRS lineage; background surface partition disjoint from fine crop.
Conditional no SW/LW forcing (no fine radiative closure yet), no IX.
"""
from pathlib import Path
from types import SimpleNamespace
import sys,importlib.util,math,hashlib,json
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent

def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q122=load('q128_q122','Q-122/model.py');q114=load('q128_q114','Q-114/model.py');atm=q114.q108;p=q114.p;G,R,CP,OMEGA=q114.G,q114.R,q114.CP,q114.OMEGA;CS,CD=q114.CS,q114.CD
sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()

def subset(m,idx):
 idx=np.atleast_1d(idx);return SimpleNamespace(n=len(idx),xyz=m.xyz[idx],area=m.area[idx],radius=m.radius)

def initialize(case='valles_fine',seed_fraction=0.,Tg=None,wind_ms=None,upper_fraction=.005,bulk_fraction=.002,upperT=185.,bulkT=None):
 """Use actual Q116/Q122 opening. Upper cloud and coarse surface water are
 preassigned from the same unactivated local GRS reserve, alongside Q122
 preassigned vapor if requested. No Q114 separate Q101 bank is used.
 """
 if not all(math.isfinite(x)and 0<=x<=.1 for x in (upper_fraction,bulk_fraction)) or upper_fraction+bulk_fraction>.1:raise ValueError('finite opening allocation')
 x=q122.opening(case,seed_fraction=seed_fraction,Tg=Tg,wind_ms=wind_ms);q,x['bank']=x['q'].copy(),x['bank'].copy();m=x['m'];j=x['fp']['parent'];A=m.area;z=x['z'];q,a=atm.geometry(q,z);E0=a['E'][j].copy()
 fineArea=float(x['fp']['A'].sum());bg=1-fineArea/A[j]
 if not (0<bg<1):raise ValueError('disjoint region/background area')
 # Two opening transfers from the same remaining reserve, only once.
 available=float(x['bank'][j]);upper=upper_fraction*available;bulk=bulk_fraction*available;x['bank'][j]-=upper+bulk
 if upper+bulk>available or x['bank'][j]<0:raise ValueError('finite opening donor')
 if upper>0:
  old=q[j,1].copy();sig=old[0]+upper/A[j];W=old[5]+upper/A[j];dry=sig-W;u=a['u'][j,1]
  if not p.Tmin<=upperT<273.15:raise ValueError('explicit conditional cloud-ice opening')
  # Actual Q114 initialization: finite equilibrium ice/vapour at given T, no
  # newly supplied heat during integration and no inferred cloud mass.
  v=float(atm.th.th.sat_v(np.array([upperT]),np.array([sig]),np.array([W]),p,'ice')[0]);i=W-v
  q[j,1,0]=sig;q[j,1,1:4]=sig*u;q[j,1,5]=W;q[j,1,6]=v;q[j,1,7]=0.
  q[j,1,4]=CP*dry*upperT+v*atm.th.phase_enthalpy(upperT,'vapour',p)+i*atm.th.phase_enthalpy(upperT,'ice',p)+.5*sig*np.dot(u,u)
 q,a=atm.geometry(q,z);Tbase=a['T'][:,0].copy();F=np.zeros(m.n);F[j]=bulk/A[j]
 if bulkT is not None:Tbase[j]=bulkT
 s=q114.ground.surface_state(F,Tbase,Tbase,m,p,CS,CD)
 # Q114 normalized surface energies use the full parent area. Explicitly
 # reserve only complement of footprint background dry thermal capacity.
 s[j:j+1]=q114.ground.surface_state(F[j],Tbase[j],Tbase[j],subset(m,[j]),p,CS*bg,CD*bg)
 x.update(q=q,s=s,fineArea=fineArea,bg=bg,openingUpperKg=upper,openingBulkKg=bulk,openingUpperEnergyDeltaJ=float((a['E'][j]-E0).sum()*A[j]),openingBulkGroundEnergyJ=float((s[j,1]+s[j,2]+G*z[j]*s[j,0])*A[j]),openingUpperT=upperT,openingBulkT=float(Tbase[j]),openingRoundingKg=float(np.longdouble(x['bank'][j])-np.longdouble(available)+np.longdouble(upper)+np.longdouble(bulk)))
 return x

def actual_ground(q,s,z,m,dt,k,r,settle,omega,j,bg):
 """Q114 actual ground exchange on all other cells; exact same Q45 ground
 exchange/drag on parent background fraction. No fine condensate sink here.
 The fraction of falling ice reaching background is bg*(1-exp(-rate dt)).
 Parent fine-contact closure excludes particle fallout, explicit remainder.
 """
 q,a=atm.geometry(q,z);ids=np.flatnonzero(np.arange(m.n)!=j);mb=subset(m,ids)
 ro,so,_,fo=q114.ground_exchange(q[ids],s[ids],z[ids],mb,dt,k,r,settle,omega,p)
 # Parent actual Q114 lower drag and Q45 solver with disjoint substrate units.
 active=(atm.constituent(q)[:,:,2][:,0]>0)&settle;rate,v,kn,re=q114.drag_rate(a,0,r,active)
 # Exact complement-only settled fraction (not first-order rate*bg).
 f=float(bg*(-math.expm1(-float(rate[j])*dt)));scaled=-math.log1p(-f)/dt
 pp=q114.col.q55.layer_params(q[j],p)[0];mj=subset(m,[j]);rj,sj,fj=q114.ground.exchange(q[j,:1],s[j:j+1],mj,pp,dt,CS*bg,CD*bg,k*bg,scaled)
 out=q.copy();ss=s.copy();out[ids]=ro;ss[ids]=so;out[j,0]=rj[0];ss[j]=sj[0];out,_=atm.geometry(out,z)
 flow={key:np.zeros_like(vv,shape=(m.n,*vv.shape[1:]))for key,vv in fo.items()}
 for key,vv in fo.items():flow[key][ids]=vv
 for key,vv in fj.items():flow[key][j]=vv[0]
 lost=(q[j,:,1:4]-out[j,:,1:4]).sum(axis=0);flow['groundAngular'][j]=ss[j,3]-s[j,3];flow['groundMomentum'][j]=lost;flow['settleRate'][j]=scaled;flow['settleV'][j]=v[j];flow['settleKn'][j]=kn[j];flow['settleRe'][j]=re[j];flow['groundActive'][j]=float((q[j,0,5]>0 or s[j,0]>0) and (k>0 or settle))
 if np.any(flow['liquid_settled']>0):raise ValueError('lower liquid settling unsupported')
 # If particles would fall into footprint, no local fine settling assumption.
 potentialFine=float(atm.constituent(q)[j,0,2]*(-math.expm1(-float(rate[j])*dt))*(1-bg)*m.area[j]);actualBg=float(flow['ice_settled'][j]*m.area[j]);expectedBg=float(atm.constituent(q)[j,0,2]*f*m.area[j])
 # Ground/air book globally local, including phase projection and moving Pi h.
 _,_,B0,_,_=q114.book(q,s,z,m,omega,p);_,_,B1,_,_=q114.book(out,ss,z,m,omega,p);local=np.max(abs(B1-B0),axis=0)
 if np.max(local[:2])>1e-8 or local[2]>3e-5 or local[3]>1e-2:raise ArithmeticError('Q128 disjoint ground ledger')
 return out,ss,flow,dict(parentDrag=float(rate[j]),backgroundDrag=scaled,potentialFineIceKg=potentialFine,backgroundExpectedIceKg=expectedBg,backgroundActualIceKg=actualBg,localResidual=local.tolist())

def regional_book(T,I,L,C,fp,omega,radius,extraE=0.,extraJ=0.):
 w=I+L;xyz=q122.fineXYZ(fp);r2=radius**2*np.sum(xyz[...,:2]**2,axis=-1)
 E=np.sum(q122.solidH(T,I,L,C,fp['A'])+G*fp['z']*w,dtype=np.longdouble)+np.longdouble(extraE)
 J=np.sum((np.longdouble(omega)*r2.astype(np.longdouble))*w.astype(np.longdouble),dtype=np.longdouble)+np.longdouble(extraJ)
 return np.array([0.,w.sum(dtype=np.longdouble),E,J],np.longdouble)

def book(q,s,z,m,T,I,L,C,fp,omega,extraE=0.,extraJ=0.):
 _,_,b,_,_=q114.book(q,s,z,m,omega,p);B=np.sum(m.area[:,None].astype(np.longdouble)*b.astype(np.longdouble),axis=0,dtype=np.longdouble)
 return B+regional_book(T,I,L,C,fp,omega,m.radius,extraE,extraJ)

def step(q,s,T,I,L,x,dt,contact_on,access,K,k,r,omega,extraE=0.,extraJ=0.,fall=True,settle=True):
 """Actual Q122 contact+H followed by Q114 internal mix/fall and actual ground.
 No solar/deep radiative source, so E conserved except finite numerical residual.
 """
 z,m,fp,C=x['z'],x['m'],x['fp'],x['C'];j=fp['parent'];A=m.area;B0=book(q,s,z,m,T,I,L,C,fp,omega,extraE,extraJ)
 qh,Tn,In,Ln,cr,ar=q122.step(q,z,m,fp,T,I,L,C,dt=dt,contact_on=contact_on,access=access,omega=omega)
 # Actual separate replay only to obtain original Q108 signed terrain torque
 # and common moving work. Compare output exactly, no second state update.
 qrep,hd= q122.atm.step(ar['parent_q1'],z,m,dt,omega);qrep,_=q122.atm.geometry(qrep,z)
 if not np.array_equal(qh,qrep):raise ArithmeticError('Q122 actual Q108 replay')
 terrain=np.longdouble(dt)*np.sum(hd['St'],dtype=np.longdouble)
 extraE+=cr['relativeKEtoGroundJ'];extraJ+=cr['angularGroundRelative'];Bh=book(qh,s,z,m,Tn,In,Ln,C,fp,omega,extraE,extraJ);contactHorizontalResidual=Bh-B0;contactHorizontalResidual[3]-=terrain
 # Actual Q114 local sequence, no duplicate horizontal and no duplicate Q122
 # ground stock. Radiation off avoids making up a regional heat allocation.
 qm,lm,fm=q114.vertical_mix(qh,z,m,dt,K,omega,p);qf,lf,ff=q114.vertical_fall(qm,z,m,dt,r,omega,fall,p);qg,sg,fg,gmeta=actual_ground(qf,s,z,m,dt,k,r,settle,omega,j,x['bg'])
 B1=book(qg,sg,z,m,Tn,In,Ln,C,fp,omega,extraE,extraJ);localResidual=B1-Bh;whole=B1-B0;whole[3]-=terrain
 Jscale=max(1.,abs(B0[0])*m.radius*400.);norm=np.array([max(1.,abs(B0[0])),max(1.,abs(B0[1])),max(1.,abs(B0[2])),Jscale],np.longdouble);rel=np.asarray(abs(whole)/norm,float)
 if max(rel)>2e-11:raise ArithmeticError(('combined balance',rel))
 _,a0=atm.geometry(q,z);_,a1=atm.geometry(ar['parent_q1'],z);_,ah=atm.geometry(qh,z);_,am=atm.geometry(qm,z);_,af=atm.geometry(qf,z);_,ag=atm.geometry(qg,z)
 stages=[a0,a1,ah,am,af,ag];u=np.array([a['u'][j,0]for a in stages]);Tl=np.array([a['T'][j,0]for a in stages]);Pb=np.array([a['Pb'][j]for a in stages]);Pi=np.array([a['Pi'][j]for a in stages])
 arrays=dict(**{'contact_'+key:v for key,v in ar.items()},q_h=qh,q_mix=qm,q_fall=qf,q_final=qg,s0=s,s1=sg,T1=Tn,I1=In,L1=Ln,book0=np.asarray(B0,float),bookH=np.asarray(Bh,float),book1=np.asarray(B1,float),terrain=np.array([float(terrain)]),stagesParentT=Tl,stagesParentPb=Pb,stagesParentPi=Pi,stagesParentU=u,regionExtraEJ=np.array([extraE,extraJ]),**{'mix_'+key:v for key,v in fm.items()},**{'fall_'+key:v for key,v in ff.items()},**{'ground_'+key:v for key,v in fg.items()})
 res=dict(contact=cr,ground=gmeta,terrainTorque=float(terrain),contactHorizontalResidual=np.asarray(contactHorizontalResidual,float).tolist(),actualQ114LocalResidual=np.asarray(localResidual,float).tolist(),wholeResidual=np.asarray(whole,float).tolist(),wholeRelative=rel.tolist(),inertialRelative=float(abs(whole[2]+omega*whole[3])/max(1.,abs(B0[2]+omega*B0[3]))),parentT=Tl.tolist(),parentPb=Pb.tolist(),parentPi=Pi.tolist(),parentU=u.tolist(),parentMixMassKg=float(fm['mixMass'][j]*A[j]),parentFallKg=float(ff['fallMass'][j]*A[j]),parentGroundIceKg=float(fg['ice_settled'][j]*A[j]),parentGroundEvapKg=float(fg['evaporated'][j]*A[j]),parentGroundDepKg=float(fg['deposited'][j]*A[j]),parentGroundAngular=float(fg['groundAngular'][j]*A[j]),globalGroundEvapKg=float(A@fg['evaporated']),globalGroundDepKg=float(A@fg['deposited']),globalGroundIceKg=float(A@fg['ice_settled']),globalMixMassKg=float(A@fm['mixMass']),globalFallKg=float(A@ff['fallMass']),surfaceWaterKg=float(A@sg[:,0]),fineWaterKg=float((In+Ln).sum()),airWaterKg=float(A@qg[:,:,5].sum(axis=1)))
 return qg,sg,Tn,In,Ln,extraE,extraJ,res,arrays
