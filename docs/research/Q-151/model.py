"""Actual Q146 frozen variable gas dynamics, Q145 computed particle size.
Only conditional Q107 drag updated; no cloud optical feedback.
"""
from pathlib import Path
import sys,importlib.util,types,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
K=load('q151_q146',D/'Q-146/bridge.py');B=K.B;A=K.A;p=K.p;G=B.G;RD=K.RD;th=B.th;Q107=B.q114.q107
class RadiusGuard(ValueError):
 def __init__(self,stage,i,j,r,T,P,reason):
  self.detail=dict(stage=stage,cell=int(i),layer=int(j),radius=float(r),temperature=float(T),pressure=float(P),reason=str(reason));super().__init__(f'{stage}: cell={i}, layer={j}, r={r:.12g}, T={T:.12g}, P={P:.12g}: {reason}')
def release(q,N):
 N=N.copy();rel=np.where(K.ice(q)==0,N[:,:,2],0.);N[:,:,0]+=rel;N[:,:,2]-=rel
 return N,rel
def radii(q,C,N,z,Rs,cp,stage,mode,enable=(True,True)):
 _,a=K.geom(q,C,z,Rs,cp);I=K.ice(q);active=N[:,:,2];base=np.column_stack((a['Pb'],a['Pi']));_,fac,_,_=B.q114.geometry_factors(a);R=np.divide(a['r'],a['d']);Cp=np.divide(a['cp'],a['d']);r=np.zeros_like(I);v=r.copy();kn=r.copy();re=r.copy();rate=r.copy();used=r.copy()
 orphan=np.where((I>0)&(active<=0),I,0.)
 if np.any(orphan>1e-12):raise ValueError('positive ice without counted active nuclei')
 # Q146 arithmetic tolerance only: do not create or delete tiny residual ice.
 for i,j in np.argwhere((I>0)&(active>0)):
  rr=K.M.radius(float(I[i,j]),float(active[i,j]),RD);r[i,j]=rr
  # The Q107 drag law is specifically a CO2 proxy. Actual R/cp are used for
  # atmospheric EOS and pressure/geometry; never silently alter gas law.
  if abs(R[i,j]/p.R-1)>.05:raise ValueError('Q107 composition proxy outside 5 percent dry R')
  dr=rr if mode=='dynamic' else 3e-6;used[i,j]=dr
  if not enable[j] and mode=='fixed':continue
  # Dynamic branch validates even an output candidate; no unsupported state
  # can be committed silently or advanced under a clipped radius.
  try:d=Q107.drag(float(a['T'][i,j]),float(base[i,j]),dr)
  except ValueError as ex:raise RadiusGuard(stage,i,j,dr,a['T'][i,j],base[i,j],ex) from ex
  if enable[j]:v[i,j]=d['v'];kn[i,j]=d['Kn'];re[i,j]=d['Re'];rate[i,j]=fac[i,j]*d['v']
 return dict(radius=r,used=used,velocity=v,Kn=kn,Re=re,rate=rate,T=a['T'],pressure=base,ice=I,R=R,cp=Cp,factor=fac,orphanIce=orphan)
def override(data):
 def drag_rate(a,j,r,active):
  np.testing.assert_array_equal(a['T'],data['T']);np.testing.assert_array_equal(a['Pi'] if j==1 else a['Pb'],data['pressure'][:,j])
  return tuple(np.where(active,data[k][:,j],0.) for k in ('rate','velocity','Kn','Re'))
 return drag_rate
def step(q,C,s,N,Ng,z,m,rec,opts,mode='dynamic'):
 if mode not in ('dynamic','fixed'):raise ValueError('explicit drag mode')
 Rs,Cps,om=opts['Rs'],opts['Cps'],opts['omega'];dt=rec[0];K.checkn(q,N,Ng)
 N,rel0=release(q,N);opening=radii(q,C,N,z,Rs,Cps,'opening',mode);q0=q.copy();N0=N.copy();Ng=Ng.copy()
 # Actual Q121 frozen mix operator, disabled ice fall only for this split.
 qm,C,vd=K.vertical(q,C,z,m,dt,opts['K'],3e-6,False,om,Rs,Cps);frac=vd['mixMass'][:,None]/q0[:,:,0];dp=N[:,0]*frac[:,0,None]-N[:,1]*frac[:,1,None];N[:,0]-=dp;N[:,1]+=dp;N,rel1=release(qm,N);Nm=N.copy();beforefall=radii(qm,C,N,z,Rs,Cps,'beforefall',mode,(False,opts['fall']))
 qm,a=K.geom(qm,C,z,Rs,Cps);I=beforefall['ice'];f=I[:,1]*(-np.expm1(-beforefall['rate'][:,1]*dt));packet=np.zeros((m.n,8));packet[:,0]=f;packet[:,5]=f;packet[:,1:4]=f[:,None]*a['u'][:,1];pos=f>0
 packet[pos,4]=f[pos]*(th.phase_enthalpy(a['T'][pos,1],'ice',p)+.5*np.sum(a['u'][pos,1]**2,axis=1));qf=qm.copy();qf[:,0]+=packet;qf[:,1]-=packet;qf,b=K.geom(qf,C,z,Rs,Cps);fw,fp,_,_=A.account(qm,a,qf,b,z)
 fallN=N[:,1,2]*np.divide(f,I[:,1],out=np.zeros_like(f),where=I[:,1]>0);N[:,1,2]-=fallN;N[:,0,2]+=fallN;N,rel2=release(qf,N);Nf=N.copy()
 qh,s,hd,_,_=K.heat(qf,C,s,z,m,rec,Rs,Cps,'clear','conditional_frozen');N,rel3=release(qh,N);Nh=N.copy();ground=radii(qh,C,N,z,Rs,Cps,'beforeground',mode,(opts['settle'],False))
 # Only the drag_rate callback changes; actual Q127/Q146 finite ground keeps
 # the same local mixture adapter and air-only frozen inversion.
 pp=types.SimpleNamespace(**dict(vars(B.q114),drag_rate=override(ground)));ex=K.clone(K.exchange,q114=pp)
 ql,s,gd,_=ex(qh,C,s,z,m,dt,opts['k'],3e-6,opts['settle'],Rs,Cps);I=ground['ice'];settle=gd['ice_settled'];settleN=N[:,0,2]*np.divide(settle,I[:,0],out=np.zeros_like(settle),where=I[:,0]>0);N[:,0,2]-=settleN;Ng+=settleN;N,rel4=release(ql,N);Nl=N.copy()
 q,C,fd=K.horizontal(ql,C,z,m,dt,om,Rs,Cps);F=fd['F'];j=np.arange(2)[None,:];l,r=m.l,m.r;don=np.where(F>=0,l[:,None],r[:,None]);fn=F[:,:,None]*N[don,j]/ql[don,j,0,None];loss=np.zeros_like(N);np.add.at(loss,l,np.maximum(fn,0));np.add.at(loss,r,np.maximum(-fn,0))
 if np.any(dt*loss/m.area[:,None,None]>N*(1+1e-13)):raise ValueError('number donor aggregate overdraw')
 N+=dt*B.q84.scat(m,-fn,fn)/m.area[:,None,None];N,rel5=release(q,N);K.checkn(q,N,Ng);Npre=N.copy();frozen=q.copy();pre=radii(q,C,N,z,Rs,Cps,'premicro',mode)
 q,N,ev=K.micro(q,C,z,N,dt,Rs,Cps,opts.get('alpha',1.),opts.get('gate','AIDA'));N,rel6=release(q,N);K.checkn(q,N,Ng)
 # Hard reject non-supported endpoint before returning any mutable state.
 end=radii(q,C,N,z,Rs,Cps,'postmicro',mode)
 _,a=K.geom(frozen,C,z,Rs,Cps);_,b=K.geom(q,C,z,Rs,Cps);W,phi,_,_=A.account(frozen,a,q,b,z);assert np.array_equal(q[:,:,:6],frozen[:,:,:6]);assert np.max(abs(fd['phase']))<1e-12
 led=dict(qs=np.stack([q0,qm,qf,qh,ql]),frozen=frozen,Nstates=np.stack([N0,Nm,Nf,Nh,Nl,Npre]),release=np.stack([rel0,rel1,rel2,rel3,rel4,rel5,rel6]),mix=vd['mixMass'],mixN=dp,fall=f,fallN=fallN,fallPacket=packet,fallWork=fw,fallPhi=fp,settle=settle,settleN=settleN,condensateEnergy=gd['condensate_energy'],vapourEnergy=gd['vapour_energy'],groundMomentum=gd['groundMomentum'],groundAngular=gd['groundAngular'],F=F,FX=fd['FX'],FE=fd['FE'],St=fd['St'],numberFace=fn,ASR=hd['ASR'],OLR=hd['OLR'],events=ev,phaseWork=W,phasePhi=phi)
 for name,d in [('fall',beforefall),('ground',ground),('end',end)]:
  for k,v in d.items():led[name+'_'+k]=v
 return q,C,s,N,Ng,led
