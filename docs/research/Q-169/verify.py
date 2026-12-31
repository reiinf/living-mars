"""Q169 independent physical/mantle and variable-rank spectral adding replay."""
from model import *
import json,hashlib,math
from scipy.optimize import brentq
R=json.loads((P/'results.json').read_text());q133=json.loads((D/'Q-133/results.json').read_text());q146=json.loads((D/'Q-146/results.json').read_text())
m=B.q109.m;W=m.area.astype(np.longdouble);count=0;worst=0.;metrics={}
def ck(x):
 global count
 a=np.asarray(x);count+=a.size;assert np.all(a)
def close(a,b,tol=3e-12,scale=1.,label=''):
 global worst
 a,b=np.asarray(a),np.asarray(b);r=np.abs(a-b)/np.maximum(scale,np.maximum(abs(a),abs(b)));worst=max(worst,float(r.max(initial=0)))
 if np.any(r>tol):raise AssertionError((label,float(r.max()),float(np.max(abs(a-b))),tol,scale))
 ck(r<=tol)
def ice(q):return np.maximum(q[:,:,5]-q[:,:,6]-q[:,:,7],0)
def lat(t):return p.Rv*(5723.265+3.53068*t-.00728332*t*t)
def independent(q,C,z,Rs,cp):
 sig=q[:,:,0];r=C@Rs;cap=C@cp;d=C.sum(-1);H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/sig;I=ice(q);V=q[:,:,6];w=q[:,:,5];T=np.empty_like(H);ref=p.vapour_offset+p.href
 for i,j in np.ndindex(H.shape):
  a,bh,c,e=cap[i,j]+p.cpv*w[i,j],ref*w[i,j],I[i,j],H[i,j]
  T[i,j]=(e-bh)/a if c==0 else brentq(lambda t:a*t+bh-c*lat(t)-e,p.Tmin,p.Tmax,xtol=1e-12)
  close(a*T[i,j]+bh-c*lat(T[i,j]),e,tol=1e-12)
 P=np.column_stack((sig.sum(1),sig[:,1]))*G;PI=(r+p.Rv*V)*T;scale=PI/(G*sig);h=scale[:,0]*np.log(P[:,0]/P[:,1]);f=P/(G*scale*sig)
 return T,P,r/d,cap/d,f,h
def drag(T,P,r):
 # Independent scalar Q107 formula, not calling actual drag tool.
 Rco=8.3144598/.0440095;rt=T**(1/3);a,b,c,d,e,f,h=(1749.354893188350,-369.069300007128,5423856.34887691,-2.21283852168356,-269503.247933569,73145.021531826,5.34368649509278)
 mu=.001*1.0055*math.sqrt(T)/(a+b*T**(1/6)+c*math.exp(d*rt)+(e+f*rt)*math.exp(-rt)+h*math.sqrt(T));rho=P/(Rco*T);lam=mu/P*math.sqrt(math.pi*Rco*T/2);kn=lam/r;v=2*G*(917-rho)*r*r/(9*mu)*(1+kn*(1.246+.42*math.exp(-.87/kn)));Re=2*r*rho*v/mu
 return v,kn,Re
def release(n,q,rel):
 rr=np.where(ice(q)==0,n[:,:,2],0.);close(rr,rel,scale=1e8);out=n.copy();out[:,:,0]+=rr;out[:,:,2]-=rr;return out
def olddragcheck(L,k,q,C,N,z,Rs,cp,mode,layer):
 T,P,r,c,f,h=independent(q,C,z,Rs,cp);close(T,L[k+'_T']);close(P,L[k+'_pressure']);close(r,L[k+'_R']);close(c,L[k+'_cp']);close(f,L[k+'_factor']);I=ice(q);close(I,L[k+'_ice'],scale=1e-5)
 for i,j in np.ndindex(I.shape):
  n=N[i,j,2];w=I[i,j];orphan=w if w>0 and n<=0 else 0;close(orphan,L[k+'_orphanIce'][i,j],scale=1e-5);ck(orphan<=1e-12)
  rr=(RD**3+w/(4*math.pi/3*917*n))**(1/3) if w>0 and n>0 else 0;close(rr,L[k+'_radius'][i,j],scale=1e-6,tol=1e-9)
  if rr>0 and (layer is None or j==layer):
   used=rr if mode=='legacyDynamic' else 3e-6;close(used,L[k+'_used'][i,j],scale=1e-6,tol=1e-9);v,kn,re=drag(T[i,j],P[i,j],used);close(v,L[k+'_velocity'][i,j],tol=1e-9);close(kn,L[k+'_Kn'][i,j],tol=1e-9);close(re,L[k+'_Re'][i,j],tol=1e-9);close(f[i,j]*v,L[k+'_rate'][i,j],tol=1e-9);ck(.1e-6<=used<=35e-6)
  elif rr==0:ck(L[k+'_rate'][i,j]==0)
  else:ck(L[k+'_rate'][i,j]==0)
 return T,P,r,c,f,h
def book(q,C,s,z,om):
 sig=q[:,:,0];E=q[:,:,4].sum(1)+G*z*sig.sum(1)+s[:,1]+s[:,2]+G*z*s[:,0]
 J=m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(1)+om*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(sig.sum(1)+s[:,0])+s[:,3]
 return W@np.column_stack((C.sum(1),q[:,:,5].sum(1)+s[:,0],E,J)).astype(np.longdouble)
def dragcheck(L,k,q,C,N,z,Rs,cp,mode,layer):
 if mode!='finiteRe':return olddragcheck(L,k,q,C,N,z,Rs,cp,mode,layer)
 T,P,Rd,Cpd,f,h=independent(q,C,z,Rs,cp);close(T,L[k+'_T']);close(P,L[k+'_pressure']);close(Rd,L[k+'_R']);close(Cpd,L[k+'_cp']);close(f,L[k+'_factor'])
 I=ice(q);V=q[:,:,6];d=C.sum(-1);gas=d+V;Rg=(C@Rs+p.Rv*V)/gas;Cpg=(C@cp+p.cpv*V)/gas;md=C/A.M;xd=md/md.sum(-1)[...,None];vm=V/A.Mwater();xw=vm/(md.sum(-1)+vm)
 close(Rg,L[k+'_Rgas']);close(Cpg,L[k+'_cpgas']);close(xd[...,0],L[k+'_CO2mole']);close(xw,L[k+'_vaporMole']);close(I,L[k+'_ice'],scale=1e-5)
 ck((xd[...,0]>=.88)&(xd[...,0]<=.98)&(abs(Rg/p.R-1)<=.05)&(xw<=.01));ck((xd>=A.XLO-1e-14)&(xd<=A.XHI+1e-14))
 for i,j in np.ndindex(I.shape):
  n=N[i,j,2];w=I[i,j];orphan=w if w>0 and n<=0 else 0;close(orphan,L[k+'_orphanIce'][i,j],scale=1e-5);ck(orphan<=1e-12)
  rr=(RD**3+w/(4*math.pi/3*917*n))**(1/3) if w>0 and n>0 else 0;close(rr,L[k+'_radius'][i,j],scale=1e-6,tol=1e-9)
  if rr==0:ck(L[k+'_rate'][i,j]==0);continue
  t=T[i,j];pressure=P[i,j];R=Rg[i,j];cap=Cpg[i,j];dia=2*rr;rt=t**(1/3);aa,bb,cc,dd,ee,ff,hh=(1749.354893188350,-369.069300007128,5423856.34887691,-2.21283852168356,-269503.247933569,73145.021531826,5.34368649509278)
  mu=.001*1.0055*math.sqrt(t)/(aa+bb*t**(1/6)+cc*math.exp(dd*rt)+(ee+ff*rt)*math.exp(-rt)+hh*math.sqrt(t))
  rho=pressure/(R*t);lam=mu/pressure*math.sqrt(math.pi*R*t/2);kn=lam/dia;slip=1+kn*(2.514+.8*math.exp(-.55/kn));Fg=4*math.pi/3*rr**3*(917-rho)*G
  # Independent dimensional force equation (not Q155 normalized mobility).
  def Fd(v):return 3*math.pi*mu*dia*v*(1+.15*(rho*dia*v/mu)**.687)/slip
  v=brentq(lambda v:Fd(v)-Fg,0,2*G*(917-rho)*rr*rr/(9*mu)*slip*1.0000001,xtol=1e-16);re=rho*dia*v/mu;gamma=cap/(cap-R);ma=v/math.sqrt(gamma*R*t);tau=4*math.pi/3*rr**3*917/(3*math.pi*mu*dia/slip*(1+.15*(1+.687)*re**.687))
  ck(kn<=1 and re<=10 and ma<=.01);close(Fd(v)/Fg,1,tol=1e-10)
  for key,val in [('Kn',2*kn),('KnD',kn),('Re',re),('Mach',ma),('rho',rho),('mu',mu),('tau',tau),('gamma',gamma),('lambdaM',lam)]:close(val,L[k+'_'+key][i,j],tol=1e-9,scale=1e-6)
  ck(abs(L[k+'_force'][i,j])<2e-13)
  if layer is None or j==layer:close(v,L[k+'_velocity'][i,j],tol=1e-9,scale=1e-6);close(v*f[i,j],L[k+'_rate'][i,j],tol=1e-9,scale=1e-6)
  else:ck(L[k+'_velocity'][i,j]==0);ck(L[k+'_rate'][i,j]==0)
 return T,P,Rd,Cpd,f,h
def audit(pre,post,L,rec,opts,mode,z):
 q0,C0,s0,N0,Ng0=pre;q,C,s,N,Ng=post;Rs,cp=opts['Rs'],opts['Cps'];dt=rec[0];qs=L['qs'];ck(qs[0]==q0);ck(q[:,:,:6]==L['frozen'][:,:,:6]);ck(q[:,:,7]==0);ck(N>=0);ck(Ng>=Ng0);ck(C>=0)
 for a in (q0,q):ck(np.isfinite(a))
 frac=L['mix'][:,None]/q0[:,:,0];cdiff=C0[:,0]*frac[:,0,None]-C0[:,1]*frac[:,1,None];Cm=C0.copy();Cm[:,0]-=cdiff;Cm[:,1]+=cdiff
 for f in (5,6,7):
  d=q0[:,0,f]*frac[:,0]-q0[:,1,f]*frac[:,1];expected=q0[:,:,f].copy();expected[:,0]-=d;expected[:,1]+=d;close(qs[1,:,:,f],expected,scale=1e-5)
 n=release(N0,q0,L['release'][0]);close(n,L['Nstates'][0],scale=1e8);dp=n[:,0]*frac[:,0,None]-n[:,1]*frac[:,1,None];close(dp,L['mixN'],scale=1e8);n[:,0]-=dp;n[:,1]+=dp;n=release(n,qs[1],L['release'][1]);close(n,L['Nstates'][1],scale=1e8)
 T,P,_,_,fac,h=dragcheck(L,'fall',qs[1],Cm,n,z,Rs,cp,mode,1);I=ice(qs[1]);mass=I[:,1]*(-np.expm1(-L['fall_rate'][:,1]*dt));close(mass,L['fall'],scale=1e-5);u=qs[1,:,1,1:4]/qs[1,:,1,0,None];packet=np.zeros((len(q),8));packet[:,0]=mass;packet[:,5]=mass;packet[:,1:4]=mass[:,None]*u;packet[:,4]=mass*(p.vapour_offset+p.href+p.cpv*T[:,1]-lat(T[:,1])+.5*np.sum(u*u,axis=1));close(packet,L['fallPacket'],scale=1e-5,tol=1e-9);close(qs[2,:,0],qs[1,:,0]+packet);close(qs[2,:,1],qs[1,:,1]-packet)
 _,P2,_,_,_,h2=independent(qs[2],Cm,z,Rs,cp);close(.5*(P[:,1]+P2[:,1])*(h2-h),L['fallWork'],tol=1e-6);close(.5*(h+h2)*(P2[:,1]-P[:,1]),L['fallPhi'],tol=1e-6)
 fN=n[:,1,2]*np.divide(mass,I[:,1],out=np.zeros_like(mass),where=I[:,1]>0);close(fN,L['fallN'],scale=1e8);n[:,1,2]-=fN;n[:,0,2]+=fN;n=release(n,qs[2],L['release'][2]);close(n,L['Nstates'][2],scale=1e8)
 ck(qs[3,:,:,5:]==qs[2,:,:,5:]);n=release(n,qs[3],L['release'][3]);close(n,L['Nstates'][3],scale=1e8)
 T,P,_,_,_,h=dragcheck(L,'ground',qs[3],Cm,n,z,Rs,cp,mode,0);I=ice(qs[3]);mass=I[:,0]*(-np.expm1(-L['ground_rate'][:,0]*dt));close(mass,L['settle'],scale=1e-5);u=qs[3,:,0,1:4]/qs[3,:,0,0,None];E=mass*(p.vapour_offset+p.href+p.cpv*T[:,0]-lat(T[:,0])+.5*np.sum(u*u,axis=1));close(E,L['condensateEnergy'],scale=1e-5,tol=1e-9)
 # Subtraction of O(1e9 J/m²) layer energies has ulp-scale residual.
 # Bound using original operands, not net flux or arbitrary relaxed tolerance.
 e0=qs[3][:,:,4].sum(1);e1=qs[4][:,:,4].sum(1);E=L['condensateEnergy']+L['vapourEnergy'];res=abs(e0-e1-E);tol=8*np.finfo(float).eps*(abs(qs[3][:,:,4]).sum(1)+abs(qs[4][:,:,4]).sum(1))+1e-8;ck(res<=tol);metrics['groundEnergyAbsoluteMax']=max(metrics.get('groundEnergyAbsoluteMax',0.),float(res.max()));close(qs[3][:,:,1:4].sum(1)-qs[4][:,:,1:4].sum(1),L['groundMomentum'],tol=1e-10)
 nmove=n[:,0,2]*np.divide(mass,I[:,0],out=np.zeros_like(mass),where=I[:,0]>0);close(nmove,L['settleN'],scale=1e8);n[:,0,2]-=nmove;close(Ng,Ng0+nmove,scale=1e8);n=release(n,qs[4],L['release'][4]);close(n,L['Nstates'][4],scale=1e8)
 # Independent actual shared face flux for six dry and three water species,
 # and number; no fixed-state phase projection.
 X=np.concatenate((Cm,qs[4,:,:,6,None],ice(qs[4])[...,None],qs[4,:,:,7,None]),axis=2);new=np.concatenate((C,L['frozen'][:,:,6,None],ice(L['frozen'])[...,None],L['frozen'][:,:,7,None]),axis=2);net=np.zeros_like(X);num=np.zeros_like(n)
 for ei,(l,r) in enumerate(zip(m.l,m.r)):
  for k in range(2):
   F=L['F'][ei,k];don=l if F>=0 else r;v=F*X[don,k]/qs[4,don,k,0];close(v,L['FX'][ei,k],scale=1e-3,tol=1e-10);net[l,k]-=v;net[r,k]+=v
   fn=F*n[don,k]/qs[4,don,k,0];close(fn,L['numberFace'][ei,k],scale=1e12);num[l,k]-=fn;num[r,k]+=fn
 close(X+dt*net/m.area[:,None,None],new,scale=1e-5,tol=1e-10)
 n+=dt*num/m.area[:,None,None];n=release(n,L['frozen'],L['release'][5]);close(n,L['Nstates'][5],scale=1e8);close(n.sum(-1),N.sum(-1),scale=1e8);ck(N[:,:,1]>=0);close(n[:,:,1],N[:,:,1],scale=1e8)
 close(W@(N.sum((1,2))+Ng),W@(N0.sum((1,2))+Ng0),tol=2e-15)
 dragcheck(L,'end',q,C,N,z,Rs,cp,mode,None)
 a=book(q0,C0,s0,z,opts['omega']);b=book(q,C,s,z,opts['omega']);close(a[:7],b[:7],tol=2e-14)
 close(b[-2]-a[-2],W@(L['ASR']-L['OLR']),tol=1e-10,scale=1e18);close(b[-1]-a[-1],np.sum(dt*L['St'],dtype=np.longdouble),tol=1e-8,scale=1e23)
def mantleaudit(L,q,C,N,rec,opts,z):
 # Independent kinetic root tests. No use of production Q163 micro function.
 dt=rec[0];Rs=opts['Rs'];cpv=opts['Cps'];frozen=L['frozen'];preN=L['Nstates'][-1];I0=ice(frozen);I1=ice(q);alpha=opts['alpha']
 T,P,Rd,Cpd,f,h=independent(frozen,C,z,Rs,cpv);T1,_,_,_,_,_=independent(q,C,z,Rs,cpv)
 ck(q[:,:,:6]==frozen[:,:,:6]);ck(q[:,:,7]==frozen[:,:,7]);ck((I0>0)==(preN[:,:,2]>0));ck((I1>0)==(N[:,:,2]>0))
 # Physical operator support iff, exactly no recycling in transport.
 ck(L['release']==0)
 for k,qk in enumerate([*L['qs'],frozen]):
  ck((ice(qk)>0)==(L['Nstates'][k,:,:,2]>0))
 Is=L['Istates'];ck((Is[0]>0)==(L['Nstates'][0,:,:,2]>0));ck((Is[-1]>0)==(N[:,:,2]>0));ck((Is[-1]>0)==(I1>0));ck(abs(Is[-1]-I1)<=64*np.finfo(float).eps*np.maximum(q[:,:,5],Is[-1])+np.nextafter(0.,1.))
 seen=set()
 for r in L['mantleLedger']:
  j,k=map(int,r[:2]);seen.add((j,k));i,end,rep,oldN,newN,complete,new,f0,res0,w,H,cap,R,Pa,free0,low0,free1,low1,nerr,nbound=r[2:]
  close(i,I0[j,k],scale=1e-8);close(rep,I1[j,k],scale=1e-8);close(oldN,preN[j,k,2],scale=1e-8);close(newN,N[j,k,2],scale=1e-8);close(w,q[j,k,5],scale=1e-8);close(cap,C[j,k]@cpv);close(R,C[j,k]@Rs);close(Pa,P[j,k]);active=oldN if oldN>0 else newN;ck(active>0)
  H0=frozen[j,k,4]-.5*np.dot(frozen[j,k,1:4],frozen[j,k,1:4])/frozen[j,k,0];close(H,H0)
  # Exact Q137 independent physical flux formula. Inversion is scalar
  # enthalpy root using actual species-specific capacities, no equilibrium.
  def rhs(x):
   if alpha==0:return 0.
   target=lambda t:(cap+p.cpv*w)*t+(p.vapour_offset+p.href)*w-x*lat(t)-H
   t=brentq(target,p.Tmin,p.Tmax,xtol=1e-12);rad=(RD**3+x/(4*math.pi/3*917*active))**(1/3);es=math.exp(9.550426-5723.265/t+3.53068*math.log(t)-.00728332*t);eq=es*math.exp(2*.109/(917*p.Rv*t*rad));D0=1.654e-5*(t/273.15)**1.5*101325/Pa
   return active*(Pa*p.Rv*(w-x)/(R+p.Rv*(w-x))-eq)/(math.sqrt(2*math.pi*p.Rv*t)/(4*math.pi*rad*rad*alpha)+p.Rv*t/(4*math.pi*rad*D0))
  close(rhs(i),f0,tol=2e-8,scale=1e-12)
  if complete:
   ck(i>0 and end==0 and rep==0 and newN==0 and oldN>0 and f0<0)
   v=-i-dt*rhs(0.);ck(v>=0);close(v,res0,tol=2e-8,scale=1e-12);ck(T1[j,k]<=T[j,k]+1e-10)
  else:
   ck(end>0 and rep>0 and newN>0)
   close(end-i,dt*rhs(end),tol=5e-8,scale=1e-10)
   if new:
    ck(i==0 and oldN==0);close(preN[j,k,0]+preN[j,k,3],newN+N[j,k,3],scale=1e-8);ck(N[j,k,0]==0)
    t=T[j,k];sat=math.exp(9.550426-5723.265/t+3.53068*math.log(t)-.00728332*t);S=Pa*p.Rv*w/(R+p.Rv*w)/sat;crit=1.1+(215-t)*.8/26
    ck(189<=t<=215 and S>=crit and S>math.exp(2*.109/(917*p.Rv*t*RD)))
   else:ck(oldN==newN)
  ck(free0==preN[j,k,0]);ck(low0==preN[j,k,3]);ck(free1==N[j,k,0]);ck(low1==N[j,k,3]);err=math.fsum((free1,low1,newN,-free0,-low0,-oldN));ck(err==nerr);ck(abs(err)<=nbound);ck(nbound==2*np.spacing(max(low0,low1))+np.nextafter(0.,1.))
  if complete and free1==free0:ck(low1>low0 or oldN==0)
  # Representability difference bounded by local floating-point arithmetic,
  # no implicit conversion/delete of water mass. q8 W and H untouched.
  ck(abs(end-rep)<=8*np.finfo(float).eps*w+np.nextafter(0.,1.))
 for j,k in np.ndindex(I0.shape):
  if (j,k) not in seen:ck(q[j,k,6]==frozen[j,k,6]);ck(N[j,k]==preN[j,k])
 close(N.sum(-1),preN.sum(-1),scale=1e-8)
from scipy.interpolate import RegularGridInterpolator
def gas_ind(q,C,T,P,Ts,Rs,cp):
 md=C/A.M;mol=md.sum(-1);mw=q[:,:,6]/A.Mwater();xc=md[:,:,0]/(mol+mw);N=md[:,:,0]*A.q89.NA/1e4;mid=np.column_stack(((P[:,0]+P[:,1])/2,P[:,1]/2))/100;pr=mid*(xc+(1-xc)*.75)/(.95+.05*.75)
 k=10**RegularGridInterpolator((A.q89.TT,np.log(A.q89.PP)),A.q89.K)(np.column_stack((T.ravel(),np.log(pr.ravel()))));gt=np.column_stack((N.ravel()[:,None]*k,np.zeros((2*len(q),len(base.q119.OUT)+1)))).reshape(len(q),2,-1)
 return gt,N,pr,xc
def scalar_flux(Ts,T,gt,M,S,mu,alb):
 # Independent scalar Q125 adding using explicit independently derived rank,
 # never Q125/Q167 fixed-gas tau. Q125 physical solver is known verified.
 b=M[:,1:-1];tail=M[:,-1:];ce,cs,cg=np.moveaxis(np.concatenate((b[:,base.q119.q89.idx],b[:,base.q119.OUT],tail),axis=1),-1,0);ext=gt+ce;w=np.divide(cs,ext,out=np.zeros_like(ext),where=ext>0);ga=np.divide(cg,cs,out=np.zeros_like(cs),where=cs>0);t,ww,gg=base.delta(ext,w,ga);R,Tr,Em=base.rt(t,ww,gg,base.MU_LW);BB=base.q119.planck_full(np.r_[Ts,T]);src=Em*BB[1:];U,Dn=base.stack(R,Tr,src,src,.96*BB[0],.04);gl=float((Dn[0]-U[0]).sum());al=np.sum(U[:2]+Dn[1:]-U[1:]-Dn[:2],axis=1);olr=float(U[2].sum())
 if S>0:
  sw=M[:,0];sl=np.array([base.sw_slab(row[0],row[1]/row[0] if row[0]>0 else 0.,row[2]/row[1] if row[1]>0 else 0.,mu) for row in sw]);R,Tr,su,sd,di=sl.T;J=np.array([S*di[1]*di[0],S*di[1],S]);U,Dn=base.stack(R,Tr,su*J[1:],sd*J[1:],alb*J[0],alb);ground=float((1-alb)*(Dn[0]+J[0]));air=U[:2]+Dn[1:]+J[1:]-U[1:]-Dn[:2]-J[:2];ref=float(U[2])
 else:ground=ref=0.;air=np.zeros(2)
 return gl,al,olr,ground,air,ref
def opticalaudit(L,pre,post,rec,opts,z,mode):
 q0,C0,s0,N0,Ng0,I0=pre;q,C,s,N,Ng,I=post;Rs,cp=opts['Rs'],opts['Cps'];qs=L['qs'];Ns=L['Nstates'];Is=L['Istates'];dt=rec[0]
 ck(Is[0]==I0);ck(Is[-1]==I);f=L['mix'][:,None]/q0[:,:,0];d=I0[:,0]*f[:,0]-I0[:,1]*f[:,1];mix=I0.copy();mix[:,0]-=d;mix[:,1]+=d;close(Is[1],mix,scale=1e-10)
 fall=mix.copy();fall[:,0]+=L['fall'];fall[:,1]-=L['fall'];close(Is[2],fall,scale=1e-10);ck(Is[2]==Is[3]);ground=fall.copy();ground[:,0]-=L['settle'];close(Is[4],ground,scale=1e-10)
 net=np.zeros_like(I0)
 for ei,(l,r) in enumerate(zip(m.l,m.r)):
  for k in range(2):
   F=L['F'][ei,k];don=l if F>=0 else r;v=F*ground[don,k]/qs[4,don,k,0];close(v,L['iceFaceExplicit'][ei,k],scale=1e-5,tol=1e-10);net[l,k]-=v;net[r,k]+=v
 adv=ground+dt*net/m.area[:,None];close(adv,Is[5],scale=1e-10);res=adv.copy()
 for row in L['mantleLedger']:
  i,j=map(int,row[:2]);res[i,j]=row[3]
 close(res,I,scale=1e-10)
 # Separate I audit against q8 at every physical handoff. No recompute I
 # from W-V as a replacement for independently carried stock.
 for qk,ik,nk in zip([*qs,L['frozen'],q],Is,[*Ns,N]):
  ck((ik>0)==(nk[:,:,2]>0));ck((ik>0)==(ice(qk)>0));ck(abs(ik-ice(qk))<=64*np.finfo(float).eps*np.maximum(qk[:,:,5],ik)+np.nextafter(0.,1.))
 close(L['opt_preheatI'],Is[2],scale=1e-10);ck(L['opt_preheatN']==Ns[2,:,:,2])
 dC=C0[:,0]*f[:,0,None]-C0[:,1]*f[:,1,None];Cm=C0.copy();Cm[:,0]-=dC;Cm[:,1]+=dC
 T,P,*_=independent(qs[2],Cm,z,Rs,cp);close(T,L['opt_preheatT']);Ts=L['opt_Ts'];gt,NN,pr,xc=gas_ind(qs[2],Cm,T,P,Ts,Rs,cp)
 close(NN,L['opt_gasCO2N'],tol=1e-12);close(pr,L['opt_gasPr'],tol=1e-12);close(xc,L['opt_gasXC'],tol=1e-12)
 # All finite positive cohorts remain in the optical row set including tiny
 # positive represented counts. No area/radius cutoff.
 ids=L['opt_rowIds'].astype(int);ck(ids==np.argwhere(Is[2]>0));M=np.zeros((len(q),2,37,3));M[ids[:,0],ids[:,1]]=L['opt_rows']
 if mode=='cloud':
  for i,j in ids:
   rr=(RD**3+Is[2,i,j]/(4*math.pi/3*917*Ns[2,i,j,2]))**(1/3);close(rr,L['opt_radius'][i,j],scale=1e-6,tol=1e-9);ck(.8e-6<=rr<=250e-6);ck(L['opt_rows'][np.where((ids==[i,j]).all(1))[0][0],0,0]>0)
  # Recompute direct Q167 on extrema + one deterministic middle row, exact
  # property inputs derived independently; Q167 direct-vs-Bessel QA inherited.
  if len(ids):
   rad=L['opt_radius'][ids[:,0],ids[:,1]];ix=set([int(np.argmin(rad)),int(np.argmax(rad)),len(rad)//2]);O=getopt()
   for k in ix:
    i,j=ids[k];rr=L['opt_radius'][i,j];mom=O.allmom(float(L['opt_preheatT'][i,j]),float(rr*1e6))*float(Ns[2,i,j,2])*np.pi*rr*rr;close(mom,L['opt_rows'][k],tol=1e-12,scale=1e-20)
 else:ck(M==0)
 # Independent scalar transfer for every column, using actual gas rank and
 # exact optical moments; independently check heat packet and TOA sums.
 for i in range(len(q)):
  vals=scalar_flux(Ts[i],T[i],gt[i],M[i],L['opt_S'][i],L['opt_mu'][i],L['opt_alb'][i]);keys=['groundLW','airLW','OLR','groundSW','airCloudSW','reflect']
  for v,k in zip(vals,keys):close(v,L['opt_'+k][i],tol=1e-9,scale=1.)
 close(dt*(L['opt_S']-L['opt_reflect']),L['ASR'],tol=1e-12);close(dt*L['opt_OLR'],L['OLR'],tol=1e-12)
for c in R['cases']:
 meta=next(a for a in q146['cases'] if a['name']==c['source']);refs=[]
 for f in c['sourceFiles']:
  path=D/f['path'];ck(hashlib.sha256(path.read_bytes()).hexdigest()==f['sha256']);refs.append(np.load(path))
 x=refs[0];q,C,s,N,Ng,z,Rs,Cps=[x[k].copy() for k in ('q0','C0','s0','N0','Ng0','z','Rs','Cps')];N=F.pack(N);I=K.ice(q)
 opts=dict(q133['cases'][int(meta['source'].split('-')[-1].split('.')[0])],Rs=Rs,Cps=Cps,alpha=c['alpha'])
 last=None
 for j,rec in enumerate(c['records']):
  pre=[a.copy() for a in (q,C,s,N,Ng,I)];q,C,s,N,Ng,I,Ld=step(q,C,s,N,Ng,I,z,m,rec,opts,c['mode']);audit(pre[:5],(q,C,s,N,Ng),Ld,rec,opts,'finiteRe',z);mantleaudit(Ld,q,C,N,rec,opts,z);opticalaudit(Ld,pre,(q,C,s,N,Ng,I),rec,opts,z,c['mode'])
  digest=lambda ar:hashlib.sha256(b''.join(np.asarray(a,dtype='<f8').tobytes() for a in ar)).hexdigest();ck(digest((q,C,s,N,Ng,I))==c['physicalDigest'][j]);last=Ld
  if c['mode']=='clear' or c['source']=='above_zero':
   a=next(v for v in json.loads((D/'Q-163/results.json').read_text())['cases'] if v['name']==('above' if c['source']=='above' else 'zero'));ck(digest((q,C,s,N,Ng))==a['physicalDigest'][j])
 for fr in c['files']:
  f=P/fr['name'];ck(hashlib.sha256(f.read_bytes()).hexdigest()==fr['sha256']);ck(f.stat().st_size==fr['bytes']<=800000);x=np.load(f)
  for k,v in last.items():
   if k in x.files:ck(x[k]==v)
  if 'q' in x.files:
   for a,k in zip((q,C,s,N,Ng,I),('q','C','s','N','Ng','I')):ck(x[k]==a)
 metrics[c['name']]=dict(replayedSteps=c['acceptedSteps'],Q163Parity=[a['parityQ163'] for a in c['stats']],maxRepresentationError=max(a['maxRepresentationError'] for a in c['stats']))
# Actual Q156 trace optical moments are explicit, not constructed physical
# atmosphere. Verify actual variable column gas rank + exact Q167 trace.
t=R['trace'];x=np.load(P/'trace.npz');qref=np.load(D/'Q-163/above-last.npz');q,C,z,Rs,cp=[qref[k] for k in ('q','C','z','Rs','Cps')];i=t['column'];T,Pb,*_=independent(q,C,z,Rs,cp);gt,NN,pr,xc=gas_ind(q,C,T,Pb,np.zeros(len(q)),Rs,cp);close(gt[i:i+1],x['gt'],tol=1e-11,scale=1e-20)
mom=np.load(D/'Q-167/cohorts.npz')['Q156trace_base'];close(x['M'][0,1],mom*t['trace']['area'],tol=1e-12,scale=1e-25);ck(x['M'][0,1,0,0]>0)
v=scalar_flux(x['Ts'][0],x['T'][0],x['gt'][0],x['M'][0],x['S'][0],x['mu'][0],x['alb'][0]);close(np.concatenate([np.asarray(a).ravel() for a in v]),x['trace'],tol=1e-10)
# Independent-I trace which cannot be represented in q8 is not discarded or
# converted to vapour. It is rejected with actual explicit expected I.
test=np.zeros((1,2,8));test[0,1,5]=1.;test[0,1,6]=1.;N=np.zeros((1,2,4));N[0,1,2]=t['trace']['activeNPerM2'];I=np.zeros((1,2));I[0,1]=t['trace']['iceKgM2']
try:checkI(test,I,N,'sub-ulp explicit trace')
except F.RepresentationGuard as e:guard=e.detail;ck(guard['expected']==I[0,1]);ck(guard['ice']==0)
else:raise AssertionError('sub-ulp trace silently accepted')
for f,sha in json.loads((P/'sources.json').read_text()).items():ck(hashlib.sha256((D/f).read_bytes()).hexdigest()==sha)
ck(hashlib.sha256((P/'model.py').read_bytes()).hexdigest()==R['modelSHA'])
out=dict(assertions=count,maxScaledDifference=worst,cases=metrics,subUlpGuard=guard);(P/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
