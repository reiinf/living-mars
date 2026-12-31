"""Q168 actual Q156 frozen moving sphere with separate finite origin-size mantle/count tracers."""
from pathlib import Path
import sys,math,inspect,numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-156'));import extended as X
C=X.C;Q=X.Q;p=X.p;M=X.K.K.M;K138=X.K.K.K;O=X.O;R0=.8e-6;CO=4*math.pi/3*M.RHO

def weights(var,bins):
 if var==0 and bins==1:return np.ones(1),np.ones(1)
 if not 0<var<=.6 or bins not in (3,5,9):raise ValueError('Q161 conditional distribution domain')
 x,w=np.polynomial.hermite.hermgauss(bins);w=w/math.sqrt(math.pi);w/=sum(w);f=np.exp(math.sqrt(2*math.log1p(var))*x);v=w*f**3;v/=sum(v);return w,v

def init(q,N,var,bins):
 w,v=weights(var,bins);I=Q.constituent(q)[:,:,2];A=N[:,:,2];B=np.zeros((*I.shape,2*bins));J=B.copy();U=np.zeros((*I.shape,2,2)) # layer, original layer, eligible/inactive
 for j in range(2):B[:,j,j*bins:(j+1)*bins]=I[:,j,None]*v;J[:,j,j*bins:(j+1)*bins]=A[:,j,None]*w;U[:,j,j,:]=N[:,j,:2]
 return B,J,U,np.zeros((len(q),2*bins))

def radius(I,N):return np.where(N>0,np.cbrt(R0**3+np.divide(I,CO*N,out=np.zeros_like(I),where=N>0)),0.)

def sync(q,I):
 # Explicit mantle tracer survives sub-ulp q8 W−V representation. Never
 # erase positive trace ice or fabricate a nucleus to fit a rounded residual.
 q=q.copy();W=q[:,:,5];total=I.sum(axis=2);implicit=Q.constituent(q)[:,:,2];tol=128*np.finfo(float).eps*np.maximum(W,1e-30)
 if np.any(abs(implicit-total)>tol):raise ArithmeticError('Q168 q8/cohort mass discrepancy beyond roundoff')
 if np.any(total>W) or np.any(total<0):raise ArithmeticError('Q168 finite cohort water stock')
 q[:,:,6]=W-total;err=Q.constituent(q)[:,:,2]-total
 if np.any(abs(err)>tol):raise ArithmeticError('Q168 q8 representation')
 return q,err

def validate(q,I,N,z,broad):
 if np.any(I<0) or np.any(N<0) or np.any((I>0)&(N<=0)):raise ArithmeticError('Q168 finite cohort stock/count')
 _,g=K138.geom(q,z,p);T=g['T'];P=np.column_stack((g['Pb'],g['Pi']));_,fac,_,_=C.geometry_factors(g);r=radius(I,N);v=np.zeros_like(I);Re=v.copy();Kn=v.copy();Ma=v.copy()
 for c,l,k in np.argwhere(I>0):
  rr=float(r[c,l,k]);tt=float(T[c,l]);pp=float(P[c,l]);
  try:f=X.D155.drag(tt,pp,rr)
  except (ValueError,ArithmeticError) as e:raise ValueError(f'Q168 Q155 guard cell={c} layer={l} cohort={k} r={rr:.12g} T={tt:.12g} P={pp:.12g}: {e}') from e
  if broad and (rr<.8e-6*(1-1e-14) or rr>250e-6 or not 160<=tt<=270):raise ValueError(f'Q168 Q167 independent optical guard cell={c} layer={l} cohort={k} r={rr:.12g} T={tt:.12g} I={I[c,l,k]:.12g} N={N[c,l,k]:.12g}')
  v[c,l,k]=f['v'];Re[c,l,k]=f['Re'];Kn[c,l,k]=f['KnD'];Ma[c,l,k]=f['Mach']
 return dict(r=r,v=v,Re=Re,KnD=Kn,Ma=Ma,rate=v*fac[:,:,None],T=T,P=P,u=g['u'])

def phase(q,I,N,U,z,dt,alpha,wgt,reverse=False):
 q=q.copy();I=I.copy();N=N.copy();U=U.copy();_,g=K138.geom(q,z,p);P=np.column_stack((g['Pb'],g['Pi']));bins=len(wgt);changes=np.zeros_like(I);release=np.zeros_like(I);born=np.zeros_like(N)
 # Common layer enthalpy and finite shared vapor, sequential bounded roots
 # per Q161. Alternate bin order by step; no independent copy of vapor.
 for c,l in np.argwhere((q[:,:,5]>0)|(N.sum(axis=2)>0)):
  row=q[c,l];Pa=float(P[c,l]);W=float(row[5]);d=float(row[0]-W);H=float(row[4]-.5*np.dot(row[1:4],row[1:4])/row[0]);total=float(I[c,l].sum());T=float(g['T'][c,l]);act=N[c,l].sum();S=M.pv(Pa,d,W-total)/M.psat(T) if T<=273.16 else 0.;crit=M.critical(T,'AIDA')
  if T>273.16:
   if total>0 or act>0:raise ValueError('Q168 ice-only phase domain')
   continue
  if act==0 and crit is not None and S>=crit and S>M.pressure_eq(T,R0)/M.psat(T):
   for orig in range(2):
    n=U[c,l,orig,0];sl=slice(orig*bins,(orig+1)*bins);N[c,l,sl]=n*wgt;born[c,l,sl]=n*wgt;U[c,l,orig,0]=0.
  ids=np.flatnonzero(N[c,l]>0);ids=ids[::-1] if reverse else ids
  if not len(ids):continue
  eq,_=M.q108.project_layer(row[None],np.array([Pa/M.p.g]));eqI=W-eq[0,6]
  for k in ids:
   old=float(I[c,l,k]);other=float(I[c,l].sum()-old);ne=float(N[c,l,k]);we=W-other
   if we<old:raise ArithmeticError('Q168 shared vapor exhausted')
   def rhs(x):return M.flux(M.temp(H,d,W,other+x),Pa,d,we,x,ne,R0,alpha)
   f=rhs(old);F=lambda x:x-old-dt*rhs(x)
   if f>0 and old<we:
    b=max(old,min(we,eqI-other));new=brentq(F,old,b,xtol=1e-16) if b-old>1e-16 else old
   elif f<0 and old>0:new=0. if F(0)>=0 else brentq(F,0.,old,xtol=1e-16)
   else:new=old
   if not 0<=new<=we:raise ArithmeticError('Q168 invalid finite root')
   # Only actual finite depletion releases nucleus. No arbitrary tiny-mass cut.
   if new==0 and f<0:release[c,l,k]=ne;U[c,l,k//bins,0]+=ne;N[c,l,k]=0.
   I[c,l,k]=new;changes[c,l,k]=new-old
  q[c,l,6]=W-I[c,l].sum()
 return q,I,N,U,changes,release,born

def transport_mix(Y,f,sig):
 Y=Y.copy();ratio=f[:,None]/sig;shape=(len(Y),)+(1,)*(Y.ndim-2);d=ratio[:,0].reshape(shape)*Y[:,0]-ratio[:,1].reshape(shape)*Y[:,1];Y[:,0]-=d;Y[:,1]+=d;return Y,d

def transport_face(Y,F,qlocal,m,dt):
 don=np.where(F>=0,m.l[:,None],m.r[:,None]);j=np.arange(2)[None,:];ratio=F/qlocal[don,j,0];X=Y[don,j];flux=ratio.reshape(ratio.shape+(1,)*(Y.ndim-2))*X;Y=Y+dt*C.q84.scat(m,-flux,flux)/m.area.reshape((m.n,)+(1,)*(Y.ndim-1));return Y,flux

import importlib.util
spec=importlib.util.spec_from_file_location('q168_q167',D/'Q-167/model.py');L=importlib.util.module_from_spec(spec);sys.modules[spec.name]=L;spec.loader.exec_module(L)
def properties(T,r,source):
 if r<=100:return O.properties(T,r,source)
 return L.properties(T,r,source)
def optical_column(Ts,T,q,I,N,S,mu,alb):
 return multicol(Ts,T,q,I,N,S,mu,alb,source='compiled')
# Reuse original Q144 actual passive SW/LW adding. Only replace single
# spherical optical moments by exact finite sum of Q144 moments per bin.
s=inspect.getsource(O.column_flux);s=s.replace('def column_flux(Ts,T,q,N,S,mu,alb,','def multicol(Ts,T,q,I,N,S,mu,alb,');s=s.replace('I=C.ice(q);T=np.asarray(T,float);N=np.asarray(N,float)','T=np.asarray(T,float);N=np.asarray(N,float);I=np.asarray(I,float)');a=s.index(' for j in np.flatnonzero(I>0):');b=s.index('\n ext=gt+CE;',a);s=s[:a]+''' for j in range(2):
  for k in np.flatnonzero(I[j]>0):
   rr=float(radius(I[j,k],N[j,k])*1e6)
   if rr>250:raise ValueError('Q168 optical cohort radius >250um')
   sw,bb,tail=properties(float(T[j]),rr,source);aa=N[j,k]*math.pi*(rr*1e-6)**2;area[j]+=aa;r[j]=max(r[j],rr);groups=np.vstack((bb[C.q119.q89.idx],bb[C.q119.OUT],tail));CE[j]+=groups[:,0]*aa;CS[j]+=groups[:,1]*aa;CG[j]+=groups[:,2]*aa;swm[j]+=sw*aa
'''+s[b:];ns=dict(O.column_flux.__globals__,radius=radius,properties=properties);exec(compile(s,'<Q168 finite sum of exact Q144 additive moments>','exec'),ns);multicol=ns['multicol']

def heat(q,s,I,N,z,m,rec,omega,broad):
 if not broad or not np.any(I>0):
  q,s,led,fr=C.heat(q,s,z,m,rec,omega,True,p);fr.update(optActive=np.zeros(m.n),optTau=np.zeros((m.n,2)),optDelta=np.zeros((m.n,8)));return q,s,led,fr
 validate(q,I,N,z,True);_,g=K138.geom(q,z,p);Ts,Td,_=C.ground.surface_decode(s,p,C.CS,C.CD);S=C.q101.q83.sun(m,rec);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);dt=rec[0];cloud=np.any(I>0,axis=(1,2));tau=np.zeros((m.n,2));delta=np.zeros((m.n,8));sr,ar,olr,pr=C.spectral(q,g,Ts,p);ASR=(1-alb)*S;frac=q[:,:,0]-q[:,:,5];frac/=frac.sum(axis=1)[:,None];H=C.q95.SENS*(Ts-g['T'][:,0]);Cd=C.q95.COND*(Ts-Td);F=dt*(.08*ASR[:,None]*frac+ar);F[:,0]+=dt*H;Fs=dt*(.92*ASR+sr-H-Cd);Fd=dt*Cd
 # Exact independent cloud rows in index order; use same conditional direct
 # IY11 source properties, no interpolated bins beyond input support.
 from concurrent.futures import ThreadPoolExecutor
 ids=np.flatnonzero(cloud);O.lib();O.q125()
 def calc(c):return optical_column(float(Ts[c]),g['T'][c],q[c],I[c],N[c],float(S[c]),float(S[c]/rec[3]),float(alb[c]))
 with ThreadPoolExecutor(max_workers=3) as pool:vals=list(pool.map(calc,ids))
 for c,(flux,meta) in zip(ids,vals):
  clear=np.r_[sr[c],ar[c],olr[c],.92*ASR[c],.08*ASR[c]*frac[c],S[c]-ASR[c]];delta[c]=dt*(flux-clear);tau[c]=meta['sw'][:,0];ASR[c]=S[c]-flux[7];olr[c]=flux[3];pr[c]=meta['pr'];F[c]=dt*(flux[1:3]+flux[5:7]);F[c,0]+=dt*H[c];Fs[c]=dt*(flux[0]+flux[4]-H[c]-Cd[c]);
 out=q.copy();ss=s.copy();out[:,:,4]+=F;ss[:,1]+=Fs;ss[:,2]+=Fd;C.ground.surface_decode(ss,p,C.CS,C.CD);led=C.account(q,out,z,m,omega,p);assert np.max(abs(F.sum(axis=1)+Fs+Fd-dt*(ASR-olr)))<1e-6
 return out,ss,led,dict(layerHeat=F,surfaceHeat=Fs,deepHeat=Fd,ASR=dt*ASR,OLR=dt*olr,incident=dt*S,sensible=dt*H,conductive=dt*Cd,spectralPressure=pr,optActive=cloud.astype(float),optTau=tau,optDelta=delta)

def run_step(q,s,I,N,U,Ng,z,m,rec,omega,*,var,bins,alpha,broad,reverse=False):
 q=q.copy();s=s.copy();I=I.copy();N=N.copy();U=U.copy();Ng=Ng.copy();dt=rec[0];w,_=weights(var,bins);led={};errs=[]
 with X.K.K.scoped():
  q,e=sync(q,I);errs.append(e);validate(q,I,N,z,broad);B0=C.book(q,s,z,m,omega,p)[2];qo=q.copy();q,mix,ff=C.vertical_mix(q,z,m,dt,1000.,omega,p);I,mi=transport_mix(I,ff['mixMass'],qo[:,:,0]);N,mn=transport_mix(N,ff['mixMass'],qo[:,:,0]);U,mu=transport_mix(U,ff['mixMass'],qo[:,:,0]);q,e=sync(q,I);errs.append(e);g=validate(q,I,N,z,broad)
  # Actual upper-to-lower cohort-specific terminal packet at frozen T,u.
  frac=-np.expm1(-g['rate'][:,1]*dt);F=I[:,1]*frac;Fn=N[:,1]*frac;mass=F.sum(axis=1);u=g['u'][:,1];h=M.hv(210) # overwritten by actual T ice enthalpy
  H=np.zeros(len(q));active=mass>0
  if np.any(active):H[active]=np.array([M.hi(t) for t in g['T'][active,1]])+.5*np.sum(u[active]*u[active],axis=1)
  pack=np.zeros((len(q),8));pack[:,0]=pack[:,5]=mass;pack[:,1:4]=mass[:,None]*u;pack[:,4]=mass*H;before=q.copy();q[:,0]+=pack;q[:,1]-=pack;I[:,0]+=F;I[:,1]-=F;N[:,0]+=Fn;N[:,1]-=Fn;q,e=sync(q,I);errs.append(e);fall=C.account(before,q,z,m,omega,p);fallR=g['r'][:,1];fallRe=g['Re'][:,1]
  q,s,rad,fr=heat(q,s,I,N,z,m,rec,omega,broad);g=validate(q,I,N,z,broad)
  frac=-np.expm1(-g['rate'][:,0]*dt);G=I[:,0]*frac;Gn=N[:,0]*frac;mass=G.sum(axis=1);u=g['u'][:,0];H=np.zeros(len(q));active=mass>0
  if np.any(active):H[active]=np.array([M.hi(t) for t in g['T'][active,0]])+.5*np.sum(u[active]*u[active],axis=1)
  gp=np.zeros((len(q),8));gp[:,0]=gp[:,5]=mass;gp[:,1:4]=mass[:,None]*u;gp[:,4]=mass*H;before=q.copy();s0=s.copy();q[:,0]-=gp;s[:,0]+=mass;s[:,1]+=gp[:,4];s[:,3]+=m.radius*np.cross(m.xyz,gp[:,1:4])[:,2];I[:,0]-=G;N[:,0]-=Gn;Ng+=Gn;q,e=sync(q,I);errs.append(e)
  # Actual Q45 vapor exchange, strictly no second settling operation.
  q,s,_,fg=C.ground_exchange(q,s,z,m,dt,3e-7,3e-6,False,omega,p);q,e=sync(q,I);errs.append(e);gr=C.account(before,q,z,m,omega,p);fg['ice_settled']=mass;fg['condensate_energy']=gp[:,4];fg['groundAngular']=s[:,3]-s0[:,3];fg['groundMomentum']=gp[:,1:4]+fg['groundMomentum'];B=C.book(q,s,z,m,omega,p)[2];loc=B-B0;loc[:,2]-=fr['ASR']-fr['OLR'];assert np.max(abs(loc[:,:2]))<1e-8 and np.max(abs(loc[:,2]))<3e-5 and np.max(abs(loc[:,3]))<1e-2
  qlocal=q.copy();Ilocal=I.copy();Nlocal=N.copy();Ulocal=U.copy();q,d=Q.step(q,z,m,dt,omega,p0=p);I,fi=transport_face(I,d['F'],qlocal,m,dt);N,fn=transport_face(N,d['F'],qlocal,m,dt);U,fu=transport_face(U,d['F'],qlocal,m,dt);q,e=sync(q,I);errs.append(e);validate(q,I,N,z,broad);frozen=q.copy();Ip=I.copy();Np=N.copy();Up=U.copy();q,I,N,U,changes,release,born=phase(q,I,N,U,z,dt,alpha,w,reverse);q,e=sync(q,I);errs.append(e);ph=C.account(frozen,q,z,m,omega,p);end=validate(q,I,N,z,broad)
  if np.any(U<0) or np.any(Ng<0) or np.any(q[:,:,5]/(q[:,:,0]-q[:,:,5])>.01) or np.any(q[:,:,7]>1e-12):raise ArithmeticError('Q168 finite trace/liquid/nuclei')
  led={key+'_'+kk:v for key,ld in [('mix',mix),('fall',fall),('rad',rad),('ground',gr),('phase',ph)] for kk,v in ld.items()};led.update(**fr,**fg,**ff,**{'h_'+k:d[k] for k in ('F','FE','Fspecies','FJP','FJA','St','Si','work','phi','phase_delta')},mixCohortI=mi,mixCohortN=mn,mixFree=mu,fallCohortI=F,fallCohortN=Fn,fallR=fallR,fallRe=fallRe,fallPacket=pack,groundCohortI=G,groundCohortN=Gn,groundR=g['r'][:,0],groundRe=g['Re'][:,0],groundPacket=gp,faceI=fi,faceN=fn,faceU=fu,localI=Ilocal,localN=Nlocal,localU=Ulocal,localQ=qlocal,preMicroI=Ip,preMicroN=Np,preMicroU=Up,phaseChange=changes,phaseRelease=release,phaseBorn=born,representationErrors=np.array(errs),endR=end['r'],endRe=end['Re'],endKnD=end['KnD'],endMa=end['Ma'])
  return q,s,I,N,U,Ng,led,frozen
