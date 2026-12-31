"""Variable-gas extension of Q151 with actual Q155 terminal mobility.
Pure CO2 viscosity remains a declared restricted proxy, no cloud optics.
"""
from pathlib import Path
import math,sys,importlib.util,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
L=load('q157_q151',D/'Q-151/model.py');D155=load('q157_q155',D/'Q-155/model.py');K=L.K;B=L.B;A=L.A;p=L.p;G=L.G;RD=L.RD;Q107=L.Q107;RadiusGuard=L.RadiusGuard
def terminal(T,P,r,R,cp,xd,water):
 # Actual gas-specific R and cp exclude condensed mass. Gas pressure is
 # hydrostatic layer-base pressure in the shared supported-loading geometry.
 # Pure CO2 viscosity is conditional, only within a stricter composition
 # domain than Q127 gas rank guard; never infer a validated mixture fit.
 xd=np.asarray(xd,float)
 if xd.shape!=(6,) or not np.isfinite(xd).all() or abs(float(np.sum(xd))-1)>1e-10 or np.any((xd<A.XLO-1e-14)|(xd>A.XHI+1e-14)) or not(.88<=xd[0]<=.98) or xd[5]!=0 or not 0<=water<=.01 or abs(R/p.R-1)>.05:raise ValueError('Q157 unsupported mixture transport property proxy')
 if not all(map(math.isfinite,(T,P,r,R,cp))) or not 155<=T<=310 or not 20<=P<=20000 or r<.1e-6 or cp<=R or R<=0:raise ValueError('Q155 inherited sparse gas domain')
 mu=D155.vmu(T);rho=P/(R*T);diam=2*r;lam=mu/P*math.sqrt(math.pi*R*T/2);Kn=lam/diam;gamma=cp/(cp-R)
 if Kn>1:raise ValueError('Q155 restricted low-M slip/early transition Kn_d<=1')
 vs=2*G*(917-rho)*r*r/(9*mu);Re_s=rho*diam*vs/mu;factor=D155.mobility(Re_s,Kn,'loth');v=vs*factor;Re=rho*diam*v/mu;Ma=v/math.sqrt(gamma*R*T)
 if Re>10 or Ma>.01:raise ValueError('Q155 finite Re<=10, Mach<=.01 domain')
 slip=D155.slip(Kn);inert=1+.15*Re**.687;Fd=3*math.pi*mu*diam*v*inert/slip;Fg=4*math.pi/3*r**3*(917-rho)*G;tau=4*math.pi/3*r**3*917/(3*math.pi*mu*diam/slip*(1+.15*(1+.687)*Re**.687))
 force=Fd/Fg-1
 if abs(force)>2e-13:raise ArithmeticError('terminal force residual')
 return dict(v=v,Kn=2*Kn,KnD=Kn,Re=Re,Mach=Ma,rho=rho,mu=mu,tau=tau,force=force,lambdaM=lam,gamma=gamma)
def radii(q,C,N,z,Rs,cp,stage,mode,enable=(True,True)):
 _,a=K.geom(q,C,z,Rs,cp);I=K.ice(q);active=N[:,:,2];base=np.column_stack((a['Pb'],a['Pi']));_,fac,_,_=B.q114.geometry_factors(a);R=np.divide(a['r'],a['d']);Cp=np.divide(a['cp'],a['d'])
 V=q[:,:,6];gas=a['d']+V;Rg=(a['r']+p.Rv*V)/gas;Cpg=(a['cp']+p.cpv*V)/gas;md=C/A.M;xd=md/md.sum(-1)[...,None];Vm=V/A.Mwater();xw=Vm/(md.sum(-1)+Vm);orphan=np.where((I>0)&(active<=0),I,0.)
 if np.any(orphan>1e-12):raise ValueError('positive ice without counted active nuclei')
 if np.any((xd<A.XLO-1e-14)|(xd>A.XHI+1e-14)) or np.any((xd[...,0]<.88)|(xd[...,0]>.98)|(xd[...,5]!=0)|(xw>.01)|(abs(Rg/p.R-1)>.05)):raise ValueError('Q157 unsupported mixture transport property proxy')
 keys=('radius','used','velocity','Kn','KnD','Re','Mach','rate','rho','mu','tau','force','lambdaM','gamma')
 data={k:np.zeros_like(I) for k in keys}
 for i,j in np.argwhere((I>0)&(active>0)):
  rr=K.M.radius(float(I[i,j]),float(active[i,j]),RD);data['radius'][i,j]=rr;data['used'][i,j]=rr
  try:d=terminal(float(a['T'][i,j]),float(base[i,j]),rr,float(Rg[i,j]),float(Cpg[i,j]),xd[i,j],float(xw[i,j]))
  except ValueError as ex:raise RadiusGuard(stage,i,j,rr,a['T'][i,j],base[i,j],ex) from ex
  # Record dimensionless terminal diagnostics even on inactive operator
  # layer; velocity/rate are zero there for exact transaction semantics.
  for k in ('Kn','KnD','Re','Mach','rho','mu','tau','force','lambdaM','gamma'):data[k][i,j]=d[k]
  if enable[j]:data['velocity'][i,j]=d['v'];data['rate'][i,j]=fac[i,j]*d['v']
 return dict(**data,T=a['T'],pressure=base,ice=I,R=R,cp=Cp,Rgas=Rg,cpgas=Cpg,CO2mole=xd[...,0],vaporMole=xw,factor=fac,orphanIce=orphan)
# Q151 exact kinetic transport transaction, override only radius closure in
# private globals. Actual Q146 gas-only optical path preserved unchanged.
newstep=K.clone(L.step,radii=radii)
def step(q,C,s,N,Ng,z,m,rec,opts,mode):
 if mode=='finiteRe':return newstep(q,C,s,N,Ng,z,m,rec,opts,'dynamic')
 if mode in ('fixed','legacyDynamic'):return L.step(q,C,s,N,Ng,z,m,rec,opts,'fixed' if mode=='fixed' else 'dynamic')
 raise ValueError('explicit drag mode')
