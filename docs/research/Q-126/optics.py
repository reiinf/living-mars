"""Q125 SW/LW on the actual moving Q114 column; exact clear/no-cloud branch."""
from pathlib import Path
import sys,importlib.util,contextlib,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-114'))
import experiment as prior
import model as coupled

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
opt=load('q126_q124',D/'Q-124/accelerated.py');q125=load('q126_q125',D/'Q-125/model.py')
assert opt.coupled is coupled and opt.x is prior
BASE=coupled.heat

# Exactly the same Q114 radiation/contact update on a cloud-bearing opening state,
# except the actual Q125 SW and LW boundaries replace dry-only fields. No cloud
# mass clipping, rescaling, new stock, or post-processing of a finished state.
def cloud_heat(q,s,z,m,record,omega,enabled,p0=coupled.p):
 q,a=coupled.q108.geometry(q,z,p0);dt=record[0];Ts,Td,L=coupled.ground.surface_decode(s,p0,coupled.CS,coupled.CD);S=coupled.q101.q83.sun(m,record);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 I=coupled.q108.constituent(q)[:,:,2];cloud=np.any(I>0,axis=1);tau=q125.K0*2.5*I
 if not enabled or not np.any(cloud):
  out,ss,led,fr=BASE(q,s,z,m,record,omega,enabled,p0);fr.update(cloudTau=tau,cloudActive=cloud,cloudSW=np.zeros((m.n,2)),cloudReflection=np.zeros(m.n),cloudLWDelta=np.zeros((m.n,3)),cloudSWDelta=np.zeros((m.n,3)));return out,ss,led,fr
 sr,ar,olr,pr=coupled.spectral(q,a,Ts,p0);ASR=(1-alb)*S;frac=q[:,:,0]-q[:,:,5];frac=frac/frac.sum(axis=1)[:,None];H=coupled.q95.SENS*(Ts-a['T'][:,0]);C=coupled.q95.COND*(Ts-Td);F=dt*(.08*ASR[:,None]*frac+ar);F[:,0]+=dt*H;Fs=dt*(.92*ASR+sr-H-C);Fd=dt*C
 csw=np.zeros((m.n,2));cref=np.zeros(m.n);clw=np.zeros((m.n,3));cswd=np.zeros((m.n,3))
 for i in np.flatnonzero(cloud):
  # Inherited finite Q89/Q119 gas and Q125 two-stream/slant guards execute per cell.
  gl,al,orr,LW=q125.lw(float(Ts[i]),a['T'][i],q[i],True,True)
  mu=float(S[i]/record[3]);eff,cloudSW,ref,SW=q125.sw(float(S[i]),mu,float(alb[i]),tau[i],True)
  oldASR=ASR[i];newASR=S[i]-ref;clw[i]=np.r_[gl-sr[i],al-ar[i]];cswd[i]=np.r_[.92*(eff-oldASR),.08*(eff-oldASR)*frac[i]+cloudSW];csw[i]=cloudSW;cref[i]=ref
  ASR[i]=newASR;olr[i]=orr;pr[i]=LW['pr'];F[i]=dt*(.08*eff*frac[i]+cloudSW+al);F[i,0]+=dt*H[i];Fs[i]=dt*(.92*eff+gl-H[i]-C[i]);Fd[i]=dt*C[i]
 out=q.copy();ss=s.copy();out[:,:,4]+=F;ss[:,1]+=Fs;ss[:,2]+=Fd;out,_=coupled.q108.geometry(out,z,p0);coupled.ground.surface_decode(ss,p0,coupled.CS,coupled.CD);led=coupled.account(q,out,z,m,omega,p0)
 err=F.sum(axis=1)+Fs+Fd-dt*(ASR-olr)
 if np.max(abs(err))>1e-6:raise ArithmeticError('Q126 actual Q125 TOA source book')
 if not np.array_equal(out[:,:,:4],q[:,:,:4]) or not np.array_equal(out[:,:,5],q[:,:,5]):raise ArithmeticError('radiation moves no mass/momentum')
 return out,ss,led,dict(layerHeat=F,surfaceHeat=Fs,deepHeat=Fd,ASR=dt*ASR,OLR=dt*olr,incident=dt*S,sensible=dt*H,conductive=dt*C,spectralPressure=pr,cloudTau=tau,cloudActive=cloud,cloudSW=dt*csw,cloudReflection=dt*cref,cloudLWDelta=dt*clw,cloudSWDelta=dt*cswd)

@contextlib.contextmanager
def scoped(p0,*,clouds=True,fast=True):
 if coupled.heat is not BASE:raise RuntimeError('nested Q126 optical scope unsupported')
 try:
  if clouds:coupled.heat=cloud_heat
  with opt.exact_session(p0,probe=True) if fast else contextlib.nullcontext():yield
 finally:coupled.heat=BASE
