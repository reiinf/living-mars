"""Private frozen-species Q121 operators; Q137/Q138 explicit kinetic source.
No global monkeypatch. Conditional gas-only optics, no size feedback.
"""
from pathlib import Path
import sys,importlib.util,types,math,numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
Q=load('q146_q133',D/'Q-133/model.py');B=Q.q121;A=Q.q127;M=load('q146_q137',D/'Q-137/model.py');p=B.p;th=B.th
G=B.G;RD=.8e-6;MD=4*np.pi/3*RD**3*2500.;LIMIT=1e-6
def clone(f,**changes):
 return types.FunctionType(f.__code__,dict(f.__globals__,**changes),f.__name__,f.__defaults__,f.__closure__)
def ice(q):return np.maximum(q[:,:,5]-q[:,:,6]-q[:,:,7],0)
def hval(T,cp,w,v,i):
 return cp*T+v*th.phase_enthalpy(T,'vapour',p)+np.where(i>0,i*(M.hi(T)),0.)
def temp(H,cp,w,i):
 v=w-i;T=(H-w*(p.vapour_offset+p.href)+i*p.Rv*(5723.265+3.53068*210-.00728332*210**2))/(cp+p.cpv*w)
 for _ in range(7):
  lat=p.Rv*(5723.265+3.53068*T-.00728332*T*T)
  diff=(cp+p.cpv*w)*T+w*(p.vapour_offset+p.href)-i*lat-H
  T-=diff/(cp+p.cpv*w-i*p.Rv*(3.53068-2*.00728332*T))
 if np.any((T<p.Tmin)|(T>p.Tmax)|((i>1e-12)&(T>th.TM))) or np.max(abs((cp+p.cpv*w)*T+w*(p.vapour_offset+p.href)-i*p.Rv*(5723.265+3.53068*T-.00728332*T*T)-H))>1e-5:raise ValueError('frozen ice caloric domain')
 return T
def project(q,C,Rs=B.Ri,Cps=B.cpi):
 d,r,cp=B.check(q,C,Rs,Cps)
 if np.any(q[:,:,7]>0):raise ValueError('kinetic liquid air unsupported')
 H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/q[:,:,0]
 return q.copy(),temp(H,cp,q[:,:,5],ice(q))
geom=clone(B.geometry,project=project)
def lower(row,d,r,cap,over,Hfixed,c,beta):
 w=row[5];v=row[6];i=max(0.,w-v-row[7]);R=r+p.Rv*v;K=.5*np.dot(row[1:4],row[1:4])/row[0]
 if row[7]>0:raise ValueError('kinetic liquid unsupported')
 cp=cap-c*beta*R
 if cp<=0:raise ValueError('frozen lower work contraction')
 T=float(temp(Hfixed,cp,w,i));h=beta*R*T;out=row.copy();out[4]=Hfixed+c*h+K
 return out,T,h,1
horizontal=clone(B.horizontal,geometry=geom,root_lower=lower)
vertical=clone(B.vertical,geometry=geom)
proxy=types.SimpleNamespace(**dict(vars(B),geometry=geom,project=project))
# Q45 ground retains equilibrium surface decode, but air temperature inversion
# is frozen at every pressure/vapour handoff. No atmospheric phase projection.
def frozen_ground(q,pp):
 s,u,w,v,d,i,l=th.masses(q)
 if np.any(l>0):raise ValueError('kinetic ground liquid air unsupported')
 H=q[:,4]-.5*s*np.sum(u*u,axis=1)
 return q.copy(),temp(H,pp.cp*d,w,i)
gt=A.ground
gtT=clone(gt.temperatures,phase=frozen_ground)
gtcheck=clone(gt.check,temperatures=gtT)
gtex=clone(gt.exchange,phase=frozen_ground,check=gtcheck)
ground=types.SimpleNamespace(**dict(vars(gt),exchange=gtex,phase=frozen_ground,temperatures=gtT,check=gtcheck))
exchange=clone(A.exchange,q121=proxy,ground=ground)
heat=clone(Q.heat,q121=proxy,ground=ground)
book=clone(A.book,q121=proxy)
def initn(q,C,z,n,Rs,Cps):
 _,a=geom(q,C,z,Rs,Cps);vol=a['PiInt']/np.column_stack((a['Pb'],a['Pi']));N=n*1e6*vol
 return np.stack((.01*N,.99*N,np.zeros_like(N)),axis=-1),np.zeros(len(q))
def checkn(q,N,Ng):
 if not np.isfinite(N).all() or not np.isfinite(Ng).all() or np.any(N<0) or np.any(Ng<0):raise ValueError('nonnegative core stock')
 if np.any(N.sum(-1)*MD/(q[:,:,0]-q[:,:,5])>LIMIT):raise ValueError('core mass exceeds 1 ppm conditional dilution')
 if np.any((ice(q)>1e-12)&(N[:,:,2]<=0)):raise ValueError('ice without counted active nuclei')
def numbers(N,Ng,m,q0,qmix,qfall,qheat,qloc,dt,vd,gd,fd):
 N=N.copy();Ng=Ng.copy();frac=vd['mixMass'][:,None]/q0[:,:,0];dp=N[:,0]*frac[:,0,None]-N[:,1]*frac[:,1,None];N[:,0]-=dp;N[:,1]+=dp
 def take(mass,I,N):
  if np.any(mass>I+1e-10):raise ValueError('ice donor overdraw')
  return N*np.divide(mass,I,out=np.zeros_like(mass),where=I>0)
 F1=take(vd['fallMass'],ice(qmix)[:,1],N[:,1,2]);N[:,1,2]-=F1;N[:,0,2]+=F1
 F2=take(gd['ice_settled'],ice(qheat)[:,0],N[:,0,2]);N[:,0,2]-=F2;Ng+=F2
 F=fd['F'];l,r=m.l,m.r;j=np.arange(2)[None,:];don=np.where(F>=0,l[:,None],r[:,None]);fn=F[:,:,None]*N[don,j]/qloc[don,j,0,None]
 loss=np.zeros_like(N);np.add.at(loss,l,np.maximum(fn,0));np.add.at(loss,r,np.maximum(-fn,0))
 if np.any(dt*loss/m.area[:,None,None]>N*(1+1e-13)):raise ValueError('number donor overdraw')
 out=N+dt*B.q84.scat(m,-fn,fn)/m.area[:,None,None]
 return out,Ng,dict(mixN=dp,fallN=F1,settleN=F2,numberFace=fn,localN=N)
def saturation(T,P,R,v):
 return P*p.Rv*v/(R+p.Rv*v)/M.psat(T)
def micro(q,C,z,N,dt,Rs,Cps,alpha=1.,gate='AIDA'):
 if not 0<=alpha<=1 or gate not in ('AIDA','high'):raise ValueError('kinetic controls')
 q=q.copy();N=N.copy();_,a=geom(q,C,z,Rs,Cps);P=np.column_stack((a['Pb'],a['Pi']));events=[]
 for j,k in np.argwhere((q[:,:,5]>0)|(N[:,:,2]>0)):
  row=q[j,k];w=row[5];i=ice(q)[j,k];R=a['r'][j,k];cp=a['cp'][j,k];H=a['H'][j,k];T=a['T'][j,k];Pa=P[j,k];S=saturation(T,Pa,R,w-i)
  if T>th.TM:
   if i>0 or N[j,k,2]>0:raise ValueError('melting outside kinetic domain')
   continue
  crit=M.critical(T,gate);oldN=N[j,k,2]
  if i<=1e-12 and oldN>0 and S<M.pressure_eq(T,RD)/M.psat(T):N[j,k,0]+=oldN;N[j,k,2]=0.;oldN=0.
  if oldN==0 and N[j,k,0]>0 and crit is not None and S>=crit and S>M.pressure_eq(T,RD)/M.psat(T):N[j,k,2]=N[j,k,0];N[j,k,0]=0.
  active=N[j,k,2]
  if active<=0:
   if i>1e-12:raise ValueError('kinetic ice without active nuclei')
   continue
  # Exact Q137 gas-kinetic and diffusion resistance, with actual R and cp sums.
  def rhs(x):
   t=float(temp(H,cp,w,x));r=M.radius(x,active,RD);delta=Pa*p.Rv*(w-x)/(R+p.Rv*(w-x))-M.pressure_eq(t,r);D0=M.D0*(t/273.15)**1.5*M.PREF/Pa
   return active*delta/(math.sqrt(2*math.pi*p.Rv*t)/(4*math.pi*r*r*alpha)+p.Rv*t/(4*math.pi*r*D0)) if alpha else 0.
  f=rhs(i);end=i
  if f>0 and i<w:
   # Actual Q49 stable *bracket* only with correct mixture adapter.
   pp=B.local_params(row,a['d'][j,k],R,cp,Pa/G);eq,_=th.equilibrium(row[None],pp);bound=max(i,w-eq[0,6])
   if bound-i>1e-16:end=brentq(lambda x:x-i-dt*rhs(x),i,bound,xtol=1e-16)
  elif f<0 and i>0:
   fun=lambda x:x-i-dt*rhs(x);end=0. if fun(0)>=0 else brentq(fun,0.,i,xtol=1e-16)
  q[j,k,6]=w-end
  if end==0 and f<0:N[j,k,0]+=active;N[j,k,2]=0.
  if end!=i or active!=oldN:events.append([j,k,T,S,crit or -1,i,end,active,M.radius(end,active,RD),f])
 return q,N,np.asarray(events).reshape(-1,10)
def step(q,C,s,N,Ng,z,m,rec,opts):
 Rs,Cps,om=opts['Rs'],opts['Cps'],opts['omega'];dt=rec[0];checkn(q,N,Ng);q0=q.copy()
 q,C,vd=vertical(q,C,z,m,dt,opts['K'],opts['r'],opts['fall'],om,Rs,Cps);qm=q0.copy();qm[:,0]-=vd['mixPacket'];qm[:,1]+=vd['mixPacket'];qf=q.copy()
 q,s,hd,_,_=heat(q,C,s,z,m,rec,Rs,Cps,'clear','conditional_frozen');qh=q.copy()
 q,s,gd,_=exchange(q,C,s,z,m,dt,opts['k'],opts['r'],opts['settle'],Rs,Cps);ql=q.copy()
 q,C,fd=horizontal(q,C,z,m,dt,om,Rs,Cps);frozen=q.copy()
 N,Ng,nd=numbers(N,Ng,m,q0,qm,qf,qh,ql,dt,vd,gd,fd);checkn(q,N,Ng)
 q,N,ev=micro(q,C,z,N,dt,Rs,Cps,opts.get('alpha',1.),opts.get('gate','AIDA'));checkn(q,N,Ng)
 _,a=geom(frozen,C,z,Rs,Cps);_,b=geom(q,C,z,Rs,Cps);W,phi,err,_=A.account(frozen,a,q,b,z)
 assert np.array_equal(q[:,:,:6],frozen[:,:,:6]) and np.array_equal(q[:,:,7],frozen[:,:,7])
 assert np.max(abs(fd['phase']))<1e-12
 return q,C,s,N,Ng,dict(**nd,mix=vd['mixMass'],fall=vd['fallMass'],settle=gd['ice_settled'],F=fd['F'],FX=fd['FX'],FE=fd['FE'],St=fd['St'],ASR=hd['ASR'],OLR=hd['OLR'],frozen=frozen,qs=np.stack([q0,qm,qf,qh,ql]),events=ev,phaseWork=W,phasePhi=phi)
