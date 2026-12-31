"""Q150 actual Q145 with Q144 spectral Mie flux at actual q/T/N stage.
No optical tables interpolated in radius; exact Q144 direct quadrature each active row.
"""
from pathlib import Path
import sys,hashlib,importlib.util,inspect,json,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-145'));import dynamic as K
C=K.C;Q=K.Q;p=K.p
spec=importlib.util.spec_from_file_location('q150_q144',D/'Q-144/model.py');O=importlib.util.module_from_spec(spec);sys.modules[spec.name]=O;spec.loader.exec_module(O)
expected=json.load(open(D/'Q-144/results.json'))['dataHashes'];assert all(hashlib.sha256((O.CACHE/k).read_bytes()).hexdigest()==v for k,v in expected.items())

def broadband_heat(q,s,N,z,m,record,omega,enabled,p0=p):
 q,a=Q.geometry(q,z,p0);dt=record[0];Ts,Td,L=C.ground.surface_decode(s,p0,C.CS,C.CD);S=C.q101.q83.sun(m,record);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 I=Q.constituent(q)[:,:,2];cloud=np.any(I>0,axis=1);active=N[:,:,2];R=np.zeros_like(I);Tau=np.zeros_like(I);delta=np.zeros((m.n,8));actual=np.zeros((m.n,8));base=np.zeros((m.n,8));count=0
 # Strict actual no-cloud branch: call exact Q114 original heat, no
 # alternate full-spectrum gas approximation for clear columns.
 if not enabled or not np.any(cloud):
  out,ss,led,fr=C.heat(q,s,z,m,record,omega,enabled,p0);fr.update(optRadius=R,optTau=Tau,optDelta=delta,optActual=actual,optBase=base,optActive=cloud.astype(float));return out,ss,led,fr
 sr,ar,olr,pr=C.spectral(q,a,Ts,p0);ASR=(1-alb)*S;frac=q[:,:,0]-q[:,:,5];frac=frac/frac.sum(axis=1)[:,None];H=C.q95.SENS*(Ts-a['T'][:,0]);Cd=C.q95.COND*(Ts-Td);F=dt*(.08*ASR[:,None]*frac+ar);F[:,0]+=dt*H;Fs=dt*(.92*ASR+sr-H-Cd);Fd=dt*Cd
 for i in np.flatnonzero(cloud):
  # Actual moving state at radiative stage after mix+fall. No forced
  # ice, no extra nuclei, same conditional IY11 data source as Q144.
  flux,meta=O.column_flux(float(Ts[i]),a['T'][i],q[i],active[i],float(S[i]),float(S[i]/record[3]),float(alb[i]),source='compiled');R[i]=meta['r']*1e-6;Tau[i]=meta['sw'][:,0]
  clear=np.r_[sr[i],ar[i],olr[i],.92*ASR[i],.08*ASR[i]*frac[i],S[i]-ASR[i]]
  actual[i]=flux;base[i]=clear;delta[i]=flux-clear
  ASR[i]=S[i]-flux[7];olr[i]=flux[3];pr[i]=meta['pr'];F[i]=dt*(flux[1:3]+flux[5:7]);F[i,0]+=dt*H[i];Fs[i]=dt*(flux[0]+flux[4]-H[i]-Cd[i]);count+=1
 out=q.copy();ss=s.copy();out[:,:,4]+=F;ss[:,1]+=Fs;ss[:,2]+=Fd;out,_=Q.geometry(out,z,p0);C.ground.surface_decode(ss,p0,C.CS,C.CD);led=C.account(q,out,z,m,omega,p0)
 err=F.sum(axis=1)+Fs+Fd-dt*(ASR-olr)
 if np.max(abs(err))>1e-6:raise ArithmeticError('Q150 actual Q144 TOA energy budget')
 if not np.array_equal(out[:,:,:4],q[:,:,:4]) or not np.array_equal(out[:,:,5:],q[:,:,5:]):raise ArithmeticError('Q150 radiation cannot change frozen species')
 return out,ss,led,dict(layerHeat=F,surfaceHeat=Fs,deepHeat=Fd,ASR=dt*ASR,OLR=dt*olr,incident=dt*S,sensible=dt*H,conductive=dt*Cd,spectralPressure=pr,optRadius=R,optTau=Tau,optDelta=dt*delta,optActual=dt*actual,optBase=dt*base,optActive=cloud.astype(float))

s=inspect.getsource(K.run_step);old='q,s,rad,fr=C.heat(q,s,z,m,record,omega,True,p);';assert s.count(old)==1;s=s.replace(old,'q,s,rad,fr=broadband_heat(q,s,N,z,m,record,omega,True,p) if broadband else C.heat(q,s,z,m,record,omega,True,p);');s=s.replace('alpha=1.,fall=True):','alpha=1.,fall=True,broadband=True):');ns=dict(K.run_step.__globals__,broadband_heat=broadband_heat);exec(compile(s,'<Q150 actual Q145 source-derived optical stage>','exec'),ns);run_step=ns['run_step']
