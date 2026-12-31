"""Q121 six-dry + three-water state coupled to Q114 finite thermal/ground.
Q89/Q13 rank opacity is a bounded CO2 gas-only conditional comparison,
not calibrated dense/moist/cloud optics. Actual Q45 finite ground transfer.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib,io,zipfile
from types import SimpleNamespace
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q121=load('q127_q121',D/'Q-121/model.py');q114=q121.q114;q108=q121.q108;q84=q121.q84;q101=q121.q101;q95=q114.q95;q89=q95.q89;q83=q95.q83;ground=q114.ground
p=q121.p;Ri=q121.Ri;cpi=q121.cpi;G=q121.G;OMEGA=q121.OMEGA;CS=q114.CS;CD=q114.CD;M=q121.q113.M
sha=lambda x:hashlib.sha256(x).hexdigest()
# Numerical admission envelope around actual Q103 canonical snapshots and
# finite Q113 redistribution. NOT measurement/empirical validity of optics
# beyond the original modern CO2/N2 fixed-profile comparison. Explicitly
# reject non-Mars-like mixtures rather than using foreign broadening for all.
XLO=np.array([.85,.015,.01,0.,0.,0.]);XHI=np.array([.98,.12,.03,.003,.006,0.])

def optical_properties(q,C,a,Ts,mode='trace_gas_only'):
 if mode not in ('trace_gas_only','clear_only'):raise ValueError('explicit Q89 gas-only optical mode required')
 Ts=np.asarray(Ts,float);T=a['T'];W=q[:,:,5];V=q[:,:,6];d=C.sum(-1);md=C/M;mol=md.sum(-1);xd=md/mol[:,:,None];mw=V/Mwater();xw=mw/(mol+mw);xc=md[:,:,0]/(mol+mw)
 if not np.isfinite(xd).all() or np.any((xd<XLO-1e-14)|(xd>XHI+1e-14)) or np.any(C[...,5]!=0):raise ValueError('Q89 dry composition proxy outside bounded Mars-like envelope')
 if np.any(W/d>.01) or np.any(xw>.01):raise ValueError('Q89 trace water mass or gas mole fraction outside 1% numerical gate')
 if mode=='clear_only' and np.any(W-V>1e-12):raise ValueError('clear-only optics cannot evaluate condensed water')
 if not np.all(np.isfinite(Ts)) or np.any((Ts<1)|(Ts>500)) or np.any((T<q89.TT[0])|(T>q89.TT[-1])):raise ValueError('Q89 spectral temperature domain')
 Pb=a['Pb'];Pi=a['Pi'];mid=np.column_stack(((Pb+Pi)/2,Pi/2))/100;pr=mid*(xc+(1-xc)*.75)/(.95+.05*.75)
 if np.any((pr<q89.PP[0])|(pr>q89.PP[-1])):raise ValueError('Q89 effective pressure midpoint outside table')
 # Actual independent CO2 molecule column, no fixed global molar fraction.
 # Same rank-table interpolation and two-layer energy transfer as Q101/Q95.
 N=md[:,:,0]*q89.NA/1e4
 return xd,xw,xc,pr,N

def Mwater():return q121.q113.Rg/p.Rv

def spectral(q,C,a,Ts,mode='trace_gas_only'):
 xd,xw,xc,pr,N=optical_properties(q,C,a,Ts,mode);T=a['T'];tf=T.ravel();pf=pr.ravel();it=np.clip(np.searchsorted(q89.TT,tf)-1,0,len(q89.TT)-2);ip=np.clip(np.searchsorted(q89.PP,pf)-1,0,len(q89.PP)-2);ft=(tf-q89.TT[it])/(q89.TT[it+1]-q89.TT[it]);fp=np.log(pf/q89.PP[ip])/np.log(q89.PP[ip+1]/q89.PP[ip]);f=ft[:,None];g=fp[:,None];K=q89.K;k0=K[it,ip]+g*(K[it,ip+1]-K[it,ip]);k1=K[it+1,ip]+g*(K[it+1,ip+1]-K[it+1,ip]);k=10**(k0+f*(k1-k0));n=len(Ts)
 absorb=(-np.expm1(-1.66*N.ravel()[:,None]*k)).reshape(n,2,-1);al,au=absorb[:,0],absorb[:,1];Bs=q89.planck_groups(Ts);Ba=q89.planck_groups(tf).reshape(n,2,-1);Bl,Bu=Ba[:,0],Ba[:,1];eps=.96
 Di=au*Bu;Ds=al*Bl+(1-al)*Di;Us=eps*Bs+(1-eps)*Ds;Ui=(1-al)*Us+al*Bl;Utop=(1-au)*Ui+au*Bu
 down=Ds.sum(axis=1);up=eps*q89.SIG*Ts**4+(1-eps)*down;surf=down-up;low=(Us+Di-Ui-Ds).sum(axis=1);upper=(Ui-Utop-Di).sum(axis=1);olr=Utop.sum(axis=1)+eps*(q89.SIG*Ts**4-Bs.sum(axis=1));air=np.column_stack((low,upper))
 if np.max(abs(surf+air.sum(axis=1)+olr))>1e-10:raise ArithmeticError('finite LW partition')
 return surf,air,olr,dict(xd=xd,xw=xw,xc=xc,pr=pr,N=N)

def book(q,C,s,z,m,omega,Rs,Cps):
 q,a=q121.geometry(q,C,z,Rs,Cps);J=q84.Jdensity(m,a['s'],a['u'],omega);Jg=omega*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*s[:,0]+s[:,3];energy=a['E'].sum(axis=1)+s[:,1]+s[:,2]+G*z*s[:,0];D=C.sum(axis=1);W=q[:,:,5].sum(axis=1)+s[:,0]
 return q,a,np.column_stack((D,W,energy,J.sum(axis=1)+Jg)),J,Jg

def account(q,a,r,b,z):
 w=.5*(a['Pi']+b['Pi'])*(b['h']-a['h']);phi=.5*(a['h']+b['h'])*(b['Pi']-a['Pi']);dE=b['E']-a['E'];expected=(r[:,:,4]-q[:,:,4])+G*z[:,None]*(r[:,:,0]-q[:,:,0])+np.column_stack((-w-phi,w+phi));err=float(np.max(abs(dE-expected)));prod=float(np.max(abs(b['Pi']*b['h']-a['Pi']*a['h']-w-phi)))
 if err>1e-4 or prod>1e-5:raise ArithmeticError('local moving interface ledger')
 return w,phi,err,prod

def heat(q,C,s,z,m,record,Rs,Cps,enabled=True,mode='trace_gas_only'):
 q,a=q121.geometry(q,C,z,Rs,Cps);dt=record[0];Ts,Td,_=ground.surface_decode(s,p,CS,CD);S=q83.sun(m,record);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 if enabled:
  sf,af,olr,op=spectral(q,C,a,Ts,mode);ASR=(1-alb)*S;frac=C.sum(-1);frac=frac/frac.sum(axis=1)[:,None];H=q95.SENS*(Ts-a['T'][:,0]);Cd=q95.COND*(Ts-Td);F=dt*(.08*ASR[:,None]*frac+af);F[:,0]+=dt*H;Fs=dt*(.92*ASR+sf-H-Cd);Fd=dt*Cd
 else:
  ASR=olr=H=Cd=np.zeros(m.n);F=np.zeros((m.n,2));Fs=Fd=np.zeros(m.n);op={k:np.zeros((m.n,2,6) if k=='xd' else (m.n,2)) for k in ('xd','xw','xc','pr','N')}
 out=q.copy();ss=s.copy();out[:,:,4]+=F;ss[:,1]+=Fs;ss[:,2]+=Fd;out,b=q121.geometry(out,C,z,Rs,Cps);ground.surface_decode(ss,p,CS,CD);w,phi,err,prod=account(q,a,out,b,z)
 if np.max(abs(F.sum(axis=1)+Fs+Fd-dt*(ASR-olr)))>1e-6:raise ArithmeticError('actual TOA source book')
 return out,ss,dict(layerHeat=F,surfaceHeat=Fs,deepHeat=Fd,ASR=dt*ASR,OLR=dt*olr,incident=dt*S,sensible=dt*H,conductive=dt*Cd,heatW=w,heatPhi=phi,**op),[err,prod]

def exchange(q,C,s,z,m,dt,k,r,settle,Rs,Cps):
 if not np.isfinite(k) or k<0:raise ValueError('finite surface exchange')
 q,a=q121.geometry(q,C,z,Rs,Cps);I=q121.constituent(q,C)[:,:,7];L=q[:,:,7]
 if settle and np.any(L[:,0]>1e-12):raise ValueError('Q107 lower liquid settling unsupported')
 active=(I[:,0]>0)&settle
 if np.any(abs(a['r'][active,0]/a['d'][active,0]/p.R-1)>.05):raise ValueError('Q107 lower drag composition proxy outside 5% reference R')
 rate,v,kn,re=q114.drag_rate(a,0,r,active);out=q.copy();ss=s.copy();flow={k:np.zeros(m.n) for k in ('ice_settled','liquid_settled','deposited','evaporated','condensate_energy','vapour_energy','grant')}
 transfer=active|((k>0)&((q[:,0,5]>0)|(s[:,0]>0)))
 for i in np.flatnonzero(transfer):
  # Actual Q45 finite surface exchange, holding effective composition fixed
  # (no dry changes), initial true overburden adapter exactly as Q114; Q121
  # reprojection uses new actual pressure at end. No fictitious mass/energy.
  pp=q121.local_params(q[i,0],a['d'][i,0],a['r'][i,0],a['cp'][i,0],q[i,:,0].sum());mi=SimpleNamespace(n=1,xyz=m.xyz[i:i+1],area=m.area[i:i+1],radius=m.radius)
  nxt,sg,fg=ground.exchange(q[i,:1],s[i:i+1],mi,pp,dt,CS,CD,k,rate[i]);out[i,0]=nxt[0];ss[i]=sg[0]
  for name in flow:flow[name][i]=fg[name][0]
 out,b=q121.geometry(out,C,z,Rs,Cps);w,phi,err,prod=account(q,a,out,b,z)
 if np.any(flow['liquid_settled']>0):raise ValueError('liquid settling unsupported')
 old=q[:,:,0]-q[:,:,5];new=out[:,:,0]-out[:,:,5];mass=(out[:,:,5]-q[:,:,5]).sum(axis=1)+ss[:,0]-s[:,0];energy=(out[:,:,4]-q[:,:,4]).sum(axis=1)+(ss[:,1:3]-s[:,1:3]).sum(axis=1);lost=(q[:,:,1:4]-out[:,:,1:4]).sum(axis=1);torque=m.radius*np.cross(m.xyz,lost)[:,2];errJ=ss[:,3]-s[:,3]-torque
 if max(np.max(abs(old-new)),np.max(abs(mass)))>1e-8 or np.max(abs(energy))>1e-4 or np.max(abs(errJ))>max(1e-7,64*np.finfo(float).eps*m.radius*np.max(abs(q[:,:,1:4]))):raise ArithmeticError('ground finite mass/KE/angular ledger')
 return out,ss,dict(**flow,groundAngular=ss[:,3]-s[:,3],groundMomentum=lost,groundW=w,groundPhi=phi,settleRate=rate,settleV=v,settleKn=kn,settleRe=re,groundActive=transfer.astype(float)),[err,prod]

def step(q,C,s,z,m,record,omega=OMEGA,Rs=Ri,Cps=cpi,*,K=1000.,r=3e-6,k=3e-7,radiation=True,mode='trace_gas_only',fall=True,settle=True,horizontal=True):
 dt=record[0]
 if not np.isfinite(dt) or dt<=0 or not np.isfinite(omega) or abs(omega)>.001:raise ValueError('finite positive step/omega')
 if not np.isfinite(r) or not .1e-6<=r<=35e-6:raise ValueError('Q107 radius domain')
 q,a,B0,J0,jg0=book(q,C,s,z,m,omega,Rs,Cps);q0=q.copy();C0=C.copy();s0=s.copy()
 q,C,vd=q121.vertical(q,C,z,m,dt,K,r,fall,omega,Rs,Cps)
 q,s,hd,he=heat(q,C,s,z,m,record,Rs,Cps,radiation,mode);q,s,gd,ge=exchange(q,C,s,z,m,dt,k,r,settle,Rs,Cps)
 q,a,Bl,Jl,jgl=book(q,C,s,z,m,omega,Rs,Cps);res=Bl-B0;res[:,-2]-=hd['ASR']-hd['OLR']
 if np.max(abs(res[:,:-2]))>1e-8 or np.max(abs(res[:,-2]))>1e-4 or np.max(abs(res[:,-1]))>2e-2:raise ArithmeticError('complete local column ground budget')
 ql=q.copy();Cl=C.copy();sl=s.copy()
 if horizontal:q,C,fd=q121.horizontal(q,C,z,m,dt,omega,Rs,Cps)
 else:
  n=m.n;e=len(m.l);z2=np.zeros((e,2));fd=dict(F=z2,FX=np.zeros((e,2,9)),FE=z2,FJP=z2,FJA=z2,St=z2,Si=z2,W=np.zeros(n),phi=np.zeros(n),phase=np.zeros((n,2,9)),localE=0.,localJ=0.,workProduct=0.,donor=0.,ac=0.,iterations=0)
 q,a,B1,J1,jg1=book(q,C,s,z,m,omega,Rs,Cps)
 if radiation:optical_properties(q,C,a,ground.surface_decode(s,p,CS,CD)[0],mode)
 if (fall or settle) and np.any(q[:,:,7]>1e-12):raise ValueError('atmosphere liquid not supported by Q107 settling closure')
 led=dict(**vd,**hd,**gd,**{'h_'+k:fd[k] for k in ('F','FX','FE','FJP','FJA','St','Si','W','phi','phase')});led.update(qlocal=ql,Clocal=Cl,slocal=sl)
 return q,C,s,led,dict(local=np.max(abs(res),axis=0),interfaces=[vd['localE'],*he,*ge,fd['localE'],fd['workProduct'],fd['localJ']],donor=fd['donor'],ac=fd['ac'],iterations=fd['iterations'])
