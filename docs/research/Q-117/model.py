"""Finite two-layer CO2 gas/solid hydrostatic column using actual Q105 EOS.
No cloud opacity, resolved convection, external cooling, kinetics calibration or IX.
"""
from pathlib import Path
import numpy as np,sys,importlib.util,math,json,hashlib,time
from scipy.optimize import brentq
P=Path(__file__).parent.resolve();D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q=load('q117_q111',D/'Q-111/model.py');m=q.m
G=m.G;CP=m.CP;TR=m.TR;R=m.q70.RT;gam=q.g
# Layers [CO2 gas, NC, suspended CO2 solid, full hydrostatic H] kg/m²,J/m².
# Ground [frost, full U], finite soil heat capacity C. Solid volume ignored.
def hs(t):return m.q70.hs(t)
def hg(t):return m.q70.hg(t)
def latent(t):return m.q70.latent(t)
def log_sat(t):return m.q70.log_sat(t)
def H(t,gas,ice):return gas*hg(t)+(ice*hs(t) if ice>0 else 0.)
def decode(h,gas,ice):
 if not np.all(np.isfinite([h,gas,ice])) or gas<=0 or ice<0:raise ValueError('finite layer stocks')
 if ice==0:
  t=TR+h/(CP*gas)
  if not 80.-1e-10<=t<=400.+1e-10:raise ValueError('gas 80..400 K domain')
  return t
 f=lambda t:H(t,gas,ice)-h
 if f(85)>1e-6 or f(200)<-1e-6:raise ValueError('ice caloric 85..200 K support')
 if abs(f(85))<=1e-6:return 85.
 if abs(f(200))<=1e-6:return 200.
 return brentq(f,85,200,xtol=1e-12)
def Ug(t,ice,C):return C*(t-TR)+(ice*hs(t) if ice>0 else 0.)
def soil(U,ice,C):
 if ice<0 or C<=0:raise ValueError('finite ground stock')
 if ice==0:
  t=TR+U/C
  if not 80.-1e-10<=t<=400.+1e-10:raise ValueError('bare ground support')
  return t
 f=lambda t:Ug(t,ice,C)-U
 if f(85)>1e-6 or f(200)<-1e-6:raise ValueError('ground frost support')
 if abs(f(85))<=1e-6:return 85.
 if abs(f(200))<=1e-6:return 200.
 return brentq(f,85,200,xtol=1e-12)
def geom(A):
 A=np.asarray(A);c,i,f=A[:,:3].T;gas=c+i;mass=gas+f;n=c+gam*i
 if np.min(A[:,:3])<0 or np.min(gas)<=0 or not np.isfinite(A).all():raise ValueError('negative layer inventory')
 t=np.array([decode(A[j,3],gas[j],f[j])for j in range(2)])
 Pi=G*mass[1];Ps=G*mass.sum();p=np.array([Ps,Pi]);x=c/n;pc=p*x
 scale=R*n*t/(G*mass);z=scale[0]*np.log1p(mass[0]/mass[1]);B=Pi*z
 # total pressure has suspended solid weight, partial via GAS composition
 meanLog=np.array([np.log(Pi)+Ps/(Ps-Pi)*np.log1p(mass[0]/mass[1])-1,np.log(Pi)-1])
 meanZ=np.array([scale[0]*(np.log(Ps)-meanLog[0]),z+scale[1]])
 PV=R*n*t;potential=PV+np.array([-B,B]);internal=A[:,3]-PV;E=internal+potential
 return dict(t=t,gas=gas,mass=mass,n=n,p=p,x=x,pc=pc,scale=scale,z=z,B=B,meanLog=meanLog,meanZ=meanZ,PV=PV,potential=potential,internal=internal,E=E)
def Ssolid(t):return CP*np.log(t)-R*log_sat(t)-latent(t)/t
def entropy(A,U,M,C):
 z=geom(A);t=z['t'];n=z['n'];x=z['x'];y=1-x
 xl=np.zeros(2);yl=np.zeros(2);np.log(x,out=xl,where=x>0);np.log(y,out=yl,where=y>0)
 S=CP*z['gas']*np.log(t)-R*n*(z['meanLog']+x*xl+y*yl)
 for j in range(2):
  if A[j,2]>0:S[j]+=A[j,2]*Ssolid(t[j])
 Tg=soil(U,M,C);return float(S.sum()+C*np.log(Tg)+(M*Ssolid(Tg) if M>0 else 0.))
def books(A,U,M):
 return np.array([A[:,0].sum()+A[:,2].sum()+M,A[:,1].sum(),A[:,3].sum()+U])
def check(A,U,M,A0,U0,M0,C):
 b=books(A,U,M)-books(A0,U0,M0);s=entropy(A,U,M,C)-entropy(A0,U0,M0,C)
 if abs(b[0])>1e-9 or abs(b[1])>1e-10 or abs(b[2])>2e-6:raise ValueError('finite conservation guard')
 return b,s
def residual(A,j):
 z=geom(A);t=z['t'][j];x=z['x'][j]
 if t<85 or t>200:
  if A[j,2]==0 and t>200 and z['pc'][j]<=np.exp(log_sat(200)):return -np.inf
  raise ValueError('atmospheric phase unsupported T')
 return np.log(x)+z['meanLog'][j]-log_sat(t) if x>0 else -np.inf
def phase(A,U,M,C,j,dt,tau):
 if dt<0 or tau<=0:raise ValueError('finite phase timescale')
 if dt==0:return A.copy(),dict(dm=0.,latentScale=0.,latentExact=0.,before=0.,after=0.,eq=0.,S=0.)
 r=residual(A,j);z=geom(A);c,i,f,h=A[j];tf=z['t'][j]
 # Whole-layer phase affinity at geometric mean pressure, not base pressure.
 cond=r>1e-11;sub=r< -1e-11 and f>0
 if not (cond or sub):return A.copy(),dict(dm=0.,latentScale=0.,latentExact=0.,before=r,after=r,eq=0.,S=0.)
 # Retain exact atmospheric weight/H. Along signed x mass conversion,
 # dS/dx=Rc log(x_CO2 exp(mean log P)/psat(T)); monotone decreasing.
 if cond:
  hi=min(c,max(0.,(H(200,c+i,f)-h)/latent(200.)))
 else:
  hi=min(f,max(0.,(h-H(85,c+i,f))/latent(85.)))
 sign=1. if cond else -1.
 # T-domain endpoint inward by one ULP iff capped below donor amount.
 donor=c if cond else f
 if hi<donor:hi=np.nextafter(hi,0.)
 def state(a):
  B=A.copy();B[j,0]-=sign*a;B[j,2]+=sign*a;return B
 if hi<=0:return A.copy(),dict(dm=0.,latentScale=0.,latentExact=0.,before=r,after=r,eq=0.,S=0.)
 r1=residual(state(hi),j)
 # sign*residual falls with a; if crosses, root at first stationary entropy.
 eq=brentq(lambda a:sign*residual(state(a),j),0.,hi,xtol=1e-12) if sign*r1<0 else hi
 dm=sign*eq*(-math.expm1(-dt/tau));B=state(abs(dm));after=residual(B,j)
 _,dS=check(B,U,M,A,U,M,C)
 if dS < -1e-7 or (sign*after<-1e-8 and abs(dm)<donor):raise ValueError('whole-layer phase affinity guard')
 tn=geom(B)['t'][j];ex=CP*z['mass'][j]*(tn-tf);release=B[j,2]*latent(tn)-f*latent(tf)
 if abs(ex-release)>1e-6:raise ValueError('atmospheric latent exact closure')
 return B,dict(dm=dm,latentScale=dm*latent(tf),latentExact=ex,before=r,after=after,eq=sign*eq,S=dS)
def ground_affinity(A,Tg,hd):
 z=geom(A);c,i,f,h=A[0];t=z['t'][0];n=z['n'][0];s=z['mass'][0];L=z['meanLog'][0];Ps=z['p'][0]
 mug=hg(t)/t-CP*np.log(t)+R*(np.log(c/n)+L+n/s*(np.log(Ps)-L)) if c>0 else -np.inf
 mus=hs(Tg)/Tg-Ssolid(Tg)
 return hd*(1/Tg-1/t)+mug-mus
def surface(A,U,M,C):
 # Exact Q105 parity when atmosphere carries no solid.
 if np.all(A[:,2]==0):
  a=A[:,[0,1,3]].copy()[None]
  u,b,ice,T,dm,pe,pmr,st=m.donor_phase(np.array([U]),a,np.array([M]),np.array([C]),gam)
  B=A.copy();B[:,[0,1,3]]=b[0];return B,float(u[0]),float(ice[0]),dict(dm=float(dm[0]),S=entropy(B,u[0],ice[0],C)-entropy(A,U,M,C),mode='Q105 exact')
 # Mixed weight generalization of actual Q105 surface donor.
 z=geom(A);Tg=soil(U,M,C);pc=z['pc'][0];c,i,f,h=A[0];Ta=z['t'][0]
 if not 85<=Tg<=200:
  if M==0 and Tg>200 and pc<=np.exp(log_sat(200)):return A.copy(),U,M,dict(dm=0.,S=0.,mode='warm bare')
  raise ValueError('surface phase support')
 r=np.log(pc)-log_sat(Tg) if pc>0 else -np.inf
 sign=1. if r>2e-10 else (-1. if r< -2e-10 and M>0 else 0.)
 if sign==0:return A.copy(),U,M,dict(dm=0.,S=0.,mode='inactive')
 hd=hg(Ta if sign>0 else Tg)
 def state(a):
  x=sign*a;B=A.copy();B[0,0]-=x;B[0,3]-=x*hd;v=U+x*hd;w=M+x;tg=soil(v,w,C)
  return B,v,w,tg
 if sign>0:
  den=hd-hs(200.);cap=min(c,max(0.,(Ug(200,M,C)-U)/den)) if den>0 else c
 else:
  den=hd-hs(85.);cap=min(M,max(0.,(U-Ug(85,M,C))/den)) if den>0 else M
 if cap<(c if sign>0 else M):cap=np.nextafter(cap,0.)
 if cap<=0 or sign*ground_affinity(A,Tg,hd)<=0:return A.copy(),U,M,dict(dm=0.,S=0.,mode='domain/adverse')
 def r_at(a):
  B,v,w,tg=state(a);p=geom(B)['pc'][0];return np.log(p)-log_sat(tg) if p>0 else -np.inf
 goal=brentq(lambda a:sign*r_at(a),0,cap,xtol=1e-12) if sign*r_at(cap)<0 else cap
 def der(a):
  B,v,w,tg=state(a);return sign*ground_affinity(B,tg,hd)
 x=brentq(der,0,goal,xtol=1e-12) if der(goal)<0 else goal
 B,v,w,tg=state(x);_,de=check(B,v,w,A,U,M,C)
 if de < -1e-7:raise ValueError('mixed finite ground phase entropy')
 return B,v,w,dict(dm=sign*x,S=de,mode='mixed weight')
def sensible(A,U,M,C,dt,K=.1):
 if dt==0 or K==0:return A.copy(),U,dict(heat=0.,S=0.)
 if np.all(A[:,2]==0):
  a=A[:,[0,1,3]][None];u,b,st=m.finite_sensible(np.array([U]),a,np.array([M]),np.array([C]),dt,gam);B=A.copy();B[:,[0,1,3]]=b[0]
  return B,float(u[0]),dict(heat=float(u[0]-U),S=entropy(B,float(u[0]),M,C)-entropy(A,U,M,C))
 t=geom(A)['t'][0];tg=soil(U,M,C)
 if t==tg:return A.copy(),U,dict(heat=0.,S=0.)
 # Q is heat into ground, finite state, no crossing. Bracket by transfer
 # all heat needed to equalize air or ground to initial colder/warmer neighbor.
 gas=A[0,0]+A[0,1];ice=A[0,2];lo=min(t,tg);hi=max(t,tg)
 # Explicit supported intersection for both temperatures.
 minG=85 if M>0 else 80;maxG=200 if M>0 else 400;minA=85 if ice>0 else 80;maxA=200 if ice>0 else 400
 low=max(Ug(minG,M,C)-U,A[0,3]-H(maxA,gas,ice));high=min(Ug(maxG,M,C)-U,A[0,3]-H(minA,gas,ice))
 if t>tg:
  a=0.;b=min(high,K*dt*(t-tg))
 else:
  a=max(low,K*dt*(t-tg));b=0.
 def f(v):return v-K*dt*(decode(A[0,3]-v,gas,ice)-soil(U+v,M,C))
 if f(a)>1e-6 or f(b)<-1e-6:raise ValueError('sensible finite endpoint domain')
 Q=brentq(f,a,b,xtol=1e-10);B=A.copy();B[0,3]-=Q;_,de=check(B,U+Q,M,A,U,M,C)
 if de<-1e-7:raise ValueError('sensible entropy')
 return B,U+Q,dict(heat=Q,S=de)
# Laesecke & Muzny dilute CO2 correlation, coefficients directly inherited Q107.
# New CO2 compact ice density and radius scenarios from Kuroda 2013 and 2022 MCS snowfall.
A_CO=(1749.354893188350,-369.069300007128,5423856.34887691,-2.21283852168356,-269503.247933569,73145.021531826,5.34368649509278)
def viscosity(T):
 if not 100<=T<=2000:raise ValueError('dilute CO2 viscosity temperature')
 a,b,c,d,e,f,h=A_CO;rt=T**(1/3)
 return .001*1.0055*math.sqrt(T)/(a+b*T**(1/6)+c*math.exp(d*rt)+(e+f*rt)*math.exp(-rt)+h*math.sqrt(T))
def fall_rate(A,j,r):
 z=geom(A);T=z['t'][j];P=z['p'][j]
 # actual modern frost range; pure CO2 gas proxy only; no high Re or low-pressure extension
 if not 100<=T<=200 or not 20<=P<=2000 or not 10e-6<=r<=64e-6:raise ValueError('CO2 compact snow drag domain')
 mu=viscosity(T);rho=P/(R*T);lam=mu/P*math.sqrt(math.pi*R*T/2);kn=lam/r
 slip=1+kn*(1.246+.42*math.exp(-.87/kn));v=2*G*(1600.-rho)*r*r/(9*mu)*slip;Re=2*r*rho*v/mu;Mach=v/math.sqrt(1.3*R*T)
 if Re>.3 or Mach>.01:raise ValueError(f'compact sphere drag beyond low Re/Mach ({Re:.6g},{Mach:.6g})')
 # pressure-continuous finite donor flux at lower interface; total mixture scale
 k=v/z['scale'][j]*(P/(G*z['mass'][j]))
 return dict(v=v,k=k,Re=Re,Kn=kn,Mach=Mach,P=P,T=T)
def set_from_E(A,E_l,total_H):
 # For chosen new masses, exact pressure-coordinate E_l=H_l-B(T_l).
 gas=A[0,0]+A[0,1];ice=A[0,2];mass=A[:,:3].sum(1);moles=A[0,0]+gam*A[0,1]
 coef=mass[1]*R*moles/mass[0]*np.log1p(mass[0]/mass[1]) # B = coef*T_l
 lo=85. if ice>0 else 80.;hi=200. if ice>0 else 400.
 f=lambda t:H(t,gas,ice)-coef*t-E_l
 if f(lo)>1e-6 or f(hi)<-1e-6:raise ValueError('settling lower energy-domain')
 T=brentq(f,lo,hi,xtol=1e-12) if f(lo)<0<f(hi) else lo if abs(f(lo))<1e-6 else hi
 B=A.copy();B[0,3]=H(T,gas,ice);B[1,3]=total_H-B[0,3];geom(B);return B
def settle(A,U,M,C,j,dt,r):
 if A[j,2]==0 or dt==0:return A.copy(),U,M,dict(fell=0.,S=0.,latent=0.,gravity=0.,supportLimited=False,rate=0.,Re=0.,Kn=0.,packetE=0.,potentialDrop=0.,energyPartitionResidual=0.)
 dr=fall_rate(A,j,r);z=geom(A);T=z['t'][j]
 want=A[j,2]*(-math.expm1(-dr['k']*dt));meanSrc=z['meanZ'][j]
 # Conditional centroid-to-centroid transport: source solid internal at
 # Tsrc plus its gravitational potential at source mean height. Transfer exact
 # physical E, not an extra mgdz source atop H. Rearrangement of shared pressure
 # interface appears automatically in E_l=H_l-B and E_u=H_u+B.
 packet=hs(T)+G*meanSrc
 def attain(a):
  B=A.copy();B[j,2]-=a
  if j==1:
   B[0,2]+=a;v=U;f=M;Elo=z['E'][0]+a*packet;Hsum=A[:,3].sum()
  else:
   v=U+a*packet;f=M+a;Elo=z['E'][0]-a*packet;Hsum=A[:,3].sum()-a*packet
  B=set_from_E(B,Elo,Hsum);soil(v,f,C);_,de=check(B,v,f,A,U,M,C)
  if de<-1e-7:raise ValueError('settling full entropy')
  return B,v,f,de
 try:B,v,f,de=attain(want);a=want;lim=False
 except ValueError:
  lo=0.;hi=want;a=0.;B=A.copy();v=U;f=M;de=0.;lim=True
  # Only safe prefix, no hidden mass. Explicit finite domain/entropy stop.
  for _ in range(40):
   mid=.5*(lo+hi)
   try:b,eith,ff,ds=attain(mid);lo=mid;B,v,f,de=b,eith,ff,ds
   except ValueError:hi=mid
  a=lo
 zz=geom(B);recvZ=zz['meanZ'][0] if j==1 else 0.;err=max(abs(zz['E'][0]-z['E'][0]-(a*packet if j==1 else -a*packet)),abs(zz['E'][1]-z['E'][1]+(a*packet if j==1 else 0.)),abs(v-U-(a*packet if j==0 else 0.)))
 if err>2e-6:raise ValueError('settling physical energy partition')
 return B,v,f,dict(fell=a,S=de,latent=0.,gravity=a*G*meanSrc,packetE=a*packet,potentialDrop=a*G*(meanSrc-recvZ),energyPartitionResidual=err,supportLimited=lim,rate=dr['k'],Re=dr['Re'],Kn=dr['Kn'])
def step(A,U,M,C,dt,tau,r,cloud=True,couple=False,both=False):
 A0=A.copy();U0=U;M0=M;d={}
 if cloud:
  A,a=phase(A,U,M,C,1,dt,tau);d.update(upperDm=a['dm'],upperLat=a['latentExact'],upperEq=a['eq'],phaseUS=a['S'])
 else:d.update(upperDm=0.,upperLat=0.,upperEq=0.,phaseUS=0.)
 # Lower outflow first; one finite step minimum transit through lower layer.
 if r:
  A,U,M,a=settle(A,U,M,C,0,dt,r);d.update(groundSnow=a['fell'],fallLS=a['S'],fallLRate=a['rate'],fallLRe=a['Re'],fallLPotential=a['potentialDrop'],fallLPacketE=a['packetE'],fallLPartition=a['energyPartitionResidual'],limitL=float(a['supportLimited']))
  A,U,M,a=settle(A,U,M,C,1,dt,r);d.update(upperFall=a['fell'],fallUS=a['S'],fallURate=a['rate'],fallURe=a['Re'],fallUPotential=a['potentialDrop'],fallUPacketE=a['packetE'],fallUPartition=a['energyPartitionResidual'],limitU=float(a['supportLimited']))
 else:
  d.update(**{k:0. for k in ('groundSnow','fallLS','fallLRate','fallLRe','fallLPotential','fallLPacketE','fallLPartition','limitL','upperFall','fallUS','fallURate','fallURe','fallUPotential','fallUPacketE','fallUPartition','limitU')})
 if A[0,2]>0 or both:
  A,a=phase(A,U,M,C,0,dt,tau);d.update(lowerDm=a['dm'],lowerLat=a['latentExact'],phaseLS=a['S'])
 else:d.update(lowerDm=0.,lowerLat=0.,phaseLS=0.)
 if couple:
  A,U,M,a=surface(A,U,M,C);d.update(surfaceDm=a['dm'],surfaceS=a['S'])
  A,U,a=sensible(A,U,M,C,dt);d.update(sensibleHeat=a['heat'],sensibleS=a['S'])
 else:d.update(surfaceDm=0.,surfaceS=0.,sensibleHeat=0.,sensibleS=0.)
 b,s=check(A,U,M,A0,U0,M0,C);z=geom(A)
 if s<-2e-7:raise ValueError('combined finite entropy guard')
 # mass-loaded atmosphere density difference at common interface (no adjustment
 # here: Q105 dry convective operator cannot be applied to solid-bearing state).
 density=(z['scale'][0]-z['scale'][1])/max(z['scale'])
 d.update(dC=b[0],dNC=b[1],dE=b[2],dS=s,contrast=density)
 return A,U,M,d
def actual(j,i):
 U,A,M,T=q.initial(j);B=np.zeros((2,4));B[:,[0,1,3]]=A[i];return B,float(U[i]),float(M[i]),float(q.C[i])
def select():
 Y=q.Y;n=q.N;cl,il,cu,iu,frost,Tg,Tl,Tu,Ps,Pc,Pu,*_=[Y[:,1+n*j:1+n*(j+1)]for j in range(18)]
 rr=np.log(Pu)-log_sat(np.clip(Tu,85,200));rr[Tu>200]=-100
 sl=cl+il;su=cu+iu;Pi=G*su;lower=np.log(Pc)+np.log(Pi)+Ps/(Ps-Pi)*np.log1p(sl/su)-1-np.log(Ps)-log_sat(np.clip(Tl,85,200));lower[Tl>200]=-100
 sel=[('primary','N85peak',q.find(271.2406),17),('primary','N75peak',q.find(270),16),('primary','S85peak',q.find(90),0),('primary','S75peak',q.find(90),1),('primary','Ncap',q.find(337.5),17),('primary','Scap',q.find(142.5),0),('primary','HEND',q.find(160),0),('primary','baseOnlyS65',q.find(90),2)]
 # Heldout rows disjoint from primary: three from upper mean positive, three
 # base-only and two no supersaturation in either layer, random fixed seed.
 rng=np.random.default_rng(11720261231);used={(j,i)for _,_,j,i in sel}
 cats=[('mean',(rr>1),3),('base',(rr>0)&(rr<=1),3),('dry',(rr<=0)&(lower<=0),2)]
 for lab,mask,k in cats:
  index=[tuple(v)for v in np.argwhere(mask)if tuple(v) not in used]
  for at in rng.choice(len(index),k,replace=False):
   j,i=index[at];sel.append(('holdout',lab+str(j)+'_'+str(i),int(j),int(i)));used.add((j,i))
 return sel,rr,lower
CONFIGS=[('retain_fast',600.,None,120.,True,False,False),('retain_slow',3600.,None,120.,True,False,False),('fall10',600.,10e-6,120.,True,False,False),('fall32',600.,32e-6,120.,True,False,False),('fall64',600.,64e-6,120.,True,False,False),('fall32_half',600.,32e-6,60.,True,False,False),('couple32',600.,32e-6,120.,True,True,False),('couple_retain',600.,None,120.,True,True,False),('both32',600.,32e-6,120.,True,True,True),('off',600.,None,120.,False,False,False)]
def vec(A,U,M):return np.r_[A.ravel(),U,M]
def desc(A,U,M,C):
 z=geom(A);return dict(Ps=z['p'][0],Pi=z['p'][1],Pc=z['pc'].tolist(),T=z['t'].tolist(),Tg=soil(U,M,C),ice=A[:,2].tolist(),solidGround=M,E=z['E'].tolist(),H=A[:,3].tolist(),potential=z['potential'].tolist(),scale=z['scale'].tolist(),contrast=(z['scale'][0]-z['scale'][1])/max(z['scale']))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 t=time.process_time();sel,base,lower=select();duration=7200.;results=[];manifest=[]
 for group,name,j,i in sel:
  A0,U0,M0,C=actual(j,i);start=books(A0,U0,M0);s0=entropy(A0,U0,M0,C);Z=geom(A0);raw={}
  for config,tau,r,dt,cloud,couple,both in CONFIGS:
   A,U,M=A0.copy(),U0,M0;rows=[vec(A,U,M)];stats=[];state='pass';reason=None;keys=None
   try:
    for at in np.arange(0.,duration,dt):
     h=min(dt,duration-at);A,U,M,st=step(A,U,M,C,h,tau,r,cloud,couple,both)
     if keys is None:keys=tuple(st)
     stats.append([st[k]for k in keys]);rows.append(vec(A,U,M))
   except (ValueError,FloatingPointError) as e:
    state='fail closed';reason=str(e)
   # Accepted prefix preserved even in rejected cases, never count as completed.
   S=entropy(A,U,M,C)-s0;b=books(A,U,M)-start
   rr=np.array(rows);raw[config+'_states']=rr
   if stats:raw[config+'_stats']=np.array(stats)
   if keys:
    ss=np.array(stats);agg={k:float(np.sum(ss[:,ix]))for ix,k in enumerate(keys) if k not in ('contrast','fallLRate','fallURate','fallLRe','fallURe','fallLPartition','fallUPartition')}
    agg.update({k:float(np.max(ss[:,keys.index(k)]))for k in ('contrast','fallLRate','fallURate','fallLRe','fallURe','fallLPartition','fallUPartition')})
   else:agg={}
   res=dict(case=name,group=group,config=config,j=j,i=i,Ls=float(q.END[j]),lat=int(q.lat[i]),rawUpperBaseLog=float(base[j,i]),rawUpperMeanLog=float(base[j,i]-1.),rawLowerMeanLog=float(lower[j,i]),Csoil=C,status=state,reason=reason,elapsedSeconds=(len(rows)-1)*dt,steps=len(rows)-1,dt=dt,tau=tau,radius=r,initial=desc(A0,U0,M0,C),final=desc(A,U,M,C),ledger=b.tolist(),dS=S,stats=agg,statKeys=list(keys or []))
   results.append(res)
  p=P/f'case-{name}.npz';np.savez_compressed(p,**raw);assert p.stat().st_size<800000
  manifest.append(dict(name=p.name,bytes=p.stat().st_size,sha=sha(p),arrays={k:dict(shape=list(v.shape),sha=hashlib.sha256(v.tobytes()).hexdigest())for k,v in raw.items()}))
  # durable partial per completed actual source window
  (P/'partial.json').write_text(json.dumps(dict(results=results,manifest=manifest),indent=2,allow_nan=False))
  print(name,'done',len(results),'CPU',time.process_time()-t,flush=True)
 counts=dict(upperBaseSup=int(np.sum(base>0)),upperMeanSup=int(np.sum(base>1)),upperBaseOnly=int(np.sum((base>0)&(base<=1))),rows=base.size)
 (P/'manifest.json').write_text(json.dumps(manifest,indent=2));(P/'results.json').write_text(json.dumps(dict(modelSha=sha(P/'model.py'),archiveSha=sha(D/'Q-105/season-series-manifest.json'),q111Sha=sha(D/'Q-111/bounds.json'),duration=duration,counts=counts,configs=CONFIGS,selection=sel,cases=results,CPU=time.process_time()-t),indent=2,allow_nan=False));(P/'partial.json').unlink()
if __name__=='__main__':main()
