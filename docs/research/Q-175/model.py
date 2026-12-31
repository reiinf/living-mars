"""Explicit V/I stocks in variable-species EOS. q8 is a rounded bulk view.
A positive mantle is never inferred from W-V. V low component carries
sub-ulp phase additions; all components use the same donor flux.
"""
from pathlib import Path
import math,sys,importlib.util,types,inspect,numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
O=load('q175_q169',D/'Q-169/model.py');F=O.F;Q=O.Q;L=O.L;K=O.K;B=O.B;A=O.A;p=O.p;G=O.G;RD=O.RD;th=B.th
def exact_add(a,b,c):
 """Nonnegative high/low expansion for a+b+c, c signed transfer.
 Keep invisible positive increments in low; explicit low rounding residual."""
 a=float(a);b=float(b);c=float(c);s=math.fsum((a,b,c));e=math.fsum((a,b,c,-s))
 if s<0 or (s==0 and e<0):raise ValueError('negative explicit vapour')
 if e<0:
  t=np.nextafter(s,-np.inf);e+=s-t;s=t
 if s<0 or e<0:raise ValueError('nonnegative explicit vapour expansion')
 rem=math.fsum((a,b,c,-s,-e))
 if abs(rem)>2*np.spacing(e)+np.nextafter(0.,1.):raise ArithmeticError('vapour compensation residual')
 return s,e,rem
def packV(V,Vlo,delta):
 h=np.empty_like(V);l=h.copy();r=h.copy()
 for j,k in np.ndindex(V.shape):h[j,k],l[j,k],r[j,k]=exact_add(V[j,k],Vlo[j,k],delta[j,k])
 return h,l,r
def view(q,V,Vlo,I):
 q=q.copy();q[:,:,6]=np.asarray(V.astype(np.longdouble)+Vlo,float);q[:,:,5]=np.asarray(V.astype(np.longdouble)+Vlo+I,float);q[:,:,7]=0.
 return q
def check(q,C,V,Vlo,I,N=None):
 if any(a.shape!=q.shape[:2] or np.any(a<0) or not np.isfinite(a).all() for a in (V,Vlo,I)):raise ValueError('positive explicit water split')
 d=C.sum(-1);W=V.astype(np.longdouble)+Vlo+I
 if np.max(abs(q[:,:,0].astype(np.longdouble)-d-W)/q[:,:,0])>1e-12 or np.any(W/d>.02) or np.any(q[:,:,7]!=0):raise ValueError('explicit split bulk stock mismatch')
 if N is not None:
  if np.any((I>0)!=(N[:,:,2]>0)) or np.any(N<0) or not np.isfinite(N).all():raise ValueError('explicit ice/count support mismatch')
  if np.any(N.sum(-1)*K.MD/d>K.LIMIT):raise ValueError('core mass exceeds dilution guard')
def htemp(H,cap,V,Vlo,I):
 # Separate sensible and latent contributions, all three nonnegative water
 # stocks. Longdouble intermediates; T represented in ordinary float.
 v=V.astype(np.longdouble)+Vlo if isinstance(V,np.ndarray) else np.longdouble(V)+Vlo
 i=np.asarray(I,np.longdouble);cp=np.asarray(cap,np.longdouble);H=np.asarray(H,np.longdouble);ref=p.vapour_offset+p.href;W=v+i
 T=(H-W*ref+i*p.Rv*(5723.265+3.53068*210-.00728332*210**2))/(cp+p.cpv*W)
 for _ in range(7):
  lat=p.Rv*(5723.265+3.53068*T-.00728332*T*T);diff=(cp+p.cpv*W)*T+W*ref-i*lat-H
  T-=diff/(cp+p.cpv*W-i*p.Rv*(3.53068-2*.00728332*T))
 if np.any((T<p.Tmin)|(T>p.Tmax)|((i>0)&(T>th.TM))):raise ValueError('explicit frozen ice caloric domain')
 return np.asarray(T,float)
def geom(q,C,z,Rs,cp,V,vl,I):
 check(q,C,V,vl,I);q=view(q,V,vl,I);d,r,cap=B.coeff(C,Rs,cp);s=q[:,:,0];u=q[:,:,1:4]/s[:,:,None];KE=.5*s*np.sum(u*u,axis=2);H=q[:,:,4]-KE;T=htemp(H,cap,V,vl,I);Pb=G*s.sum(1);Pi=G*s[:,1];PI=np.asarray((r.astype(np.longdouble)+p.Rv*(V.astype(np.longdouble)+vl))*T,float);h=PI[:,0]/(G*s[:,0])*np.log(Pb/Pi)
 E=H+KE+G*s*z[:,None]+np.column_stack((-Pi*h,Pi*h));return q,dict(T=T,s=s,u=u,Pb=Pb,Pi=Pi,PiInt=PI,h=h,zi=z+h,H=H,K=KE,E=E,d=d,r=r,cp=cap)
def explicit_root(row,d,r,cap,over,Hfixed,c,beta,V,vl,I):
 R=float(np.longdouble(r)+p.Rv*(np.longdouble(V)+vl));KE=.5*np.dot(row[1:4],row[1:4])/row[0];cap2=cap-c*beta*R
 if cap2<=0:raise ValueError('explicit work contraction')
 T=float(htemp(Hfixed,cap2,V,vl,I));h=beta*R*T;out=row.copy();out[4]=Hfixed+c*h+KE;return out,T,h,1
def horizontal(q,C,z,m,dt,omega,Rs,cp,V,vl,I):
 # Actual Q121 shared face geometry/forces/pressure-work; only constituent
 # inventory/representation and explicit phase enthalpy handoff replaced.
 src=inspect.getsource(B.horizontal);src=src.replace('def horizontal(q,C,z,m,dt,omega=OMEGA,Rs=Ri,Cps=cpi):','def horizontal(q,C,z,m,dt,omega=OMEGA,Rs=Ri,Cps=cpi):')
 src=src.replace('q,a=geometry(q,C,z,Rs,Cps)','q,a=eg(q,C,z,Rs,Cps,V,vl,I0)')
 src=src.replace('X=constituent(q,C);','X=np.concatenate((C,V[:,:,None],I0[:,:,None],np.zeros_like(I0)[...,None]),axis=2);')
 src=src.replace('mask=X[:,:,j]>16*np.finfo(float).eps*q[:,:,5]','mask=X[:,:,j]>0')
 # Need low vapour in bulk thermodynamic capacity and denominator even when
 # below double precision. Compute low flux using same shared donor.
 src=src.replace('Csum=a[\'cp\']+p.cpv*X[:,:,6];Rsum=a[\'r\']+p.Rv*X[:,:,6]',"Csum=a['cp']+p.cpv*(X[:,:,6]+vl);Rsum=a['r']+p.Rv*(X[:,:,6]+vl)")
 src=src.replace('fr=Xld/Xld.sum(-1)[...,None];FX=','fr=Xld/(Xld.sum(-1)+vl.astype(np.longdouble))[...,None];FX=')
 src=src.replace('Xn=Xld+dt*rr/A[:,None,None]','Xn=Xld+dt*rr/A[:,None,None];FL=F*vl[don,j]/np.asarray(Xld.sum(-1)+vl,float)[don,j];ln=vl+dt*q84.scat(m,-FL,FL)/A[:,None];vn=np.asarray(Xn[:,:,6],float);vnlo=np.asarray(Xn[:,:,6]-vn.astype(np.longdouble),float);Vn,Ln,_=packV(vn,ln,vnlo);In=np.asarray(Xn[:,:,7],float)')
 src=src.replace('if np.any(Xn<0):','if np.any(Xn<0) or np.any(ln<0):')
 src=src.replace('q108.checked_donors(q,F,FE,np.asarray(fc,float),FJA,dt,m)',"loss0=dt*m.accumulate(np.maximum(F,0),np.maximum(-F,0))/A[:,None];lossL=dt*m.accumulate(np.maximum(FL,0),np.maximum(-FL,0))/A[:,None];assert np.max(loss0/s)<=.2 and np.max(np.divide(lossL,vl,out=np.zeros_like(vl),where=vl>0))<=.2")

 src=src.replace('abs(Xn.sum(-1)-sn)','abs(Xn.sum(-1)+ln-sn)')
 src=src.replace('raw[:,:,5]=np.asarray(Xn[:,:,6:].sum(-1),float);raw[:,:,6]=Xn[:,:,6];raw[:,:,7]=Xn[:,:,8]','raw[:,:,5]=np.asarray(Vn.astype(np.longdouble)+Ln+In,float);raw[:,:,6]=np.asarray(Vn.astype(np.longdouble)+Ln,float);raw[:,:,7]=0.')
 src=src.replace("if np.max(abs(constituent(raw,Cn)-Xn))>1e-8:raise ArithmeticError('raw species representation')","check(raw,Cn,Vn,Ln,In)")
 src=src.replace('root_lower(raw[i,0],dry[i,0],rn[i,0],cpn[i,0],sn[i].sum(),Hfixed[i],Pn[i]-Pmid[i],beta[i])','eroot(raw[i,0],dry[i,0],rn[i,0],cpn[i,0],sn[i].sum(),Hfixed[i],Pn[i]-Pmid[i],beta[i],Vn[i,0],Ln[i,0],In[i,0])')
 src=src.replace('out,b=geometry(out,Cn,z,Rs,Cps)','out,b=eg(out,Cn,z,Rs,Cps,Vn,Ln,In)')
 src=src.replace('return out,Cn,dict(','return out,Cn,Vn,Ln,In,dict(lowFace=FL,')
 src=src.replace('phase=constituent(out,Cn)-constituent(raw,Cn)','phase=np.zeros_like(Xn,dtype=float)')
 ns=dict(B.horizontal.__globals__,eg=geom,eroot=explicit_root,check=check,packV=packV,V=V,vl=vl,I0=I);exec(compile(src,'<Q175 exact Q121 explicit split>','exec'),ns)
 return ns['horizontal'](q,C,z,m,dt,omega,Rs,cp)
def mix(q,C,V,vl,I,z,m,dt,Kmix,Rs,cp):
 q,a=geom(q,C,z,Rs,cp,V,vl,I);sig=a['s'];cf,_,_,_=B.q114.geometry_factors(a);cond=Kmix*cf;relax=cond*(1/sig[:,0]+1/sig[:,1]);f=(sig[:,0]*sig[:,1]/sig.sum(1))*(-np.expm1(-relax*dt));ratio=f[:,None]/sig
 def swap(x):
  shape=(len(x),)+((1,)*(x.ndim-2));d=x[:,0]*ratio[:,0].reshape(shape)-x[:,1]*ratio[:,1].reshape(shape);out=x.copy();out[:,0]-=d;out[:,1]+=d;return out,d
 qm,dq=swap(q);qm[:,:,0]=q[:,:,0];Cm,_=swap(C);Vm,dv=swap(V);lm,dl=swap(vl);Im,di=swap(I);qm=view(qm,Vm,lm,Im);qm,b=geom(qm,Cm,z,Rs,cp,Vm,lm,Im);w,phi,_,_=A.account(q,a,qm,b,z)
 return qm,Cm,Vm,lm,Im,dict(mixMass=f,mixIce=di,mixV=dv,mixLow=dl,mixW=w,mixPhi=phi)
def radius(q,C,V,vl,I,N,z,Rs,cp,enabled=(True,True)):
 _,a=geom(q,C,z,Rs,cp,V,vl,I);check(q,C,V,vl,I,N);Pbase=np.column_stack((a['Pb'],a['Pi']));_,fac,_,_=B.q114.geometry_factors(a);gas=a['d']+q[:,:,6];Rg=(a['r']+p.Rv*q[:,:,6])/gas;Cpg=(a['cp']+p.cpv*q[:,:,6])/gas;md=C/A.M;xd=md/md.sum(-1)[...,None];Vm=q[:,:,6]/A.Mwater();xw=Vm/(md.sum(-1)+Vm);r=np.zeros_like(I);v=r.copy();rate=r.copy();re=r.copy();kn=r.copy();ma=r.copy()
 for i,j in np.argwhere(I>0):
  rr=K.M.radius(float(I[i,j]),float(N[i,j,2]),RD);r[i,j]=rr;d=Q.terminal(float(a['T'][i,j]),float(Pbase[i,j]),rr,float(Rg[i,j]),float(Cpg[i,j]),xd[i,j],float(xw[i,j]));re[i,j]=d['Re'];kn[i,j]=d['KnD'];ma[i,j]=d['Mach']
  if enabled[j]:v[i,j]=d['v'];rate[i,j]=fac[i,j]*d['v']
 return dict(radius=r,rate=rate,velocity=v,Re=re,KnD=kn,Mach=ma,T=a['T'],pressure=Pbase,Rgas=Rg,cpgas=Cpg,factor=fac)
def ground(q,C,s,V,vl,I,N,z,m,dt,k,Rs,cp,rates,Sl):
 q,a=geom(q,C,z,Rs,cp,V,vl,I);out=q.copy();ss=s.copy();Sn=Sl.copy();In=I.copy();Vn=V.copy();ln=vl.copy();flow={key:np.zeros(len(q)) for key in ('ice_settled','deposited','evaporated','condensate_energy','vapour_energy','grant','vaporRoundoff','surfaceRoundoff')}
 for j in np.flatnonzero((I[:,0]>0)|(s[:,0]>0)|(q[:,0,5]>0)):
  # Actual Q45 two-step finite ground law with explicit V/I payload and
  # inherited local overburden adapter; surface phase remains equilibrium.
  row=q[j,0].copy();sf=ss[j:j+1].copy();d=a['d'][j,0];cap=a['cp'][j,0];R=a['r'][j,0];pp=B.local_params(row,d,R,cap,q[j,:,0].sum());T=a['T'][j,0];u=a['u'][j,0];v=V[j,0];low=vl[j,0];ice=I[j,0];f=ice*(-np.expm1(-rates[j,0]*dt));E=f*(A.ground.hi(T,pp)+.5*np.dot(u,u));mom=f*u
  ice-=f;row[5]=float(np.longdouble(v)+low+ice);row[0]=d+row[5];row[4]-=E;row[1:4]-=mom;sf[0,0],sl,srem=exact_add(sf[0,0],Sl[j],f);sf[0,1]+=E;sf[0,3]+=m.radius*np.cross(m.xyz[j],mom)[2]
  H=row[4]-.5*np.dot(row[1:4],row[1:4])/row[0];T=float(htemp(H,cap,v,low,ice));sv=sf.copy();sv[0,0]=float(np.longdouble(sf[0,0])+sl);Ts,Td,_=A.ground.surface_decode(sv,p,A.CS,A.CD);Ts=float(Ts[0]);
  if sf[0,0]>0 and A.ground.psat(Ts)>=pp.g*row[0]:raise ValueError('surface boiling outside closure')
  vp=pp.g*row[0]*p.Rv*(v+low)/(R+p.Rv*(v+low));drive=vp-A.ground.psat(Ts);want=dt*k*drive;x=min(want,v+low) if want>=0 else max(want,-float(np.longdouble(sf[0,0])+sl));pos=max(x,0.)
  u=row[1:4]/row[0];mom=pos*u;ad=x*A.ground.hv(T if x>=0 else Ts,pp)+.5*pos*np.dot(u,u);v,low,rem=exact_add(v,low,-x);row[5]=float(np.longdouble(v)+low+ice);row[6]=float(np.longdouble(v)+low);row[0]=d+row[5];row[4]-=ad;row[1:4]-=mom;sf[0,0],sl,srem2=exact_add(sf[0,0],sl,x);sf[0,1]+=ad;sf[0,3]+=m.radius*np.cross(m.xyz[j],mom)[2]
  Tnew=float(htemp(row[4]-.5*np.dot(row[1:4],row[1:4])/row[0],cap,v,low,ice));sv=sf.copy();sv[0,0]=float(np.longdouble(sf[0,0])+sl);Ts2=A.ground.surface_decode(sv,p,A.CS,A.CD)[0][0];
  if sf[0,0]>0 and A.ground.psat(Ts2)>=pp.g*row[0]:raise ValueError('surface boiling outside closure')
  after=pp.g*row[0]*p.Rv*(v+low)/(R+p.Rv*(v+low))-A.ground.psat(Ts2)
  if x!=0 and drive*after<0 and abs(after)>1e-8:raise ValueError('explicit ground exchange overshoot')
  out[j,0]=row;ss[j]=sf[0];Sn[j]=sl;Vn[j,0]=v;ln[j,0]=low;In[j,0]=ice
  for key,val in zip(flow,(f,max(x,0.),max(-x,0.),E,ad,x,rem,srem+srem2)):flow[key][j]=val
 out,b=geom(out,C,z,Rs,cp,Vn,ln,In);w,phi,_,_=A.account(q,a,out,b,z)
 return out,ss,Vn,ln,In,Sn,flow
def micro(q,C,V,vl,I,N,z,dt,Rs,cp,alpha=1.):
 q,a=geom(q,C,z,Rs,cp,V,vl,I);N=N.copy();V=V.copy();vl=vl.copy();I=I.copy();Pbase=np.column_stack((a['Pb'],a['Pi']));events=[]
 for j,k in np.argwhere((V>0)|(vl>0)|(I>0)):
  v,low,i=V[j,k],vl[j,k],I[j,k];w=float(np.longdouble(v)+low+i);R=a['r'][j,k];cap=a['cp'][j,k];H=a['H'][j,k];T=a['T'][j,k];Pa=Pbase[j,k];S=K.saturation(T,Pa,R,v+low);crit=K.M.critical(T,'AIDA');oldN=N[j,k,2];active=oldN;new=False;free0=N[j,k,0];low0=N[j,k,3];left=low0
  if T>th.TM:
   if i>0:raise ValueError('explicit mantle melting unsupported')
   continue
  if oldN==0 and (free0>0 or low0>0) and crit is not None and S>=crit and S>K.M.pressure_eq(T,RD)/K.M.psat(T) and alpha>0:active,left=F.downsum(free0,low0);new=True
  if active<=0:continue
  # Evaluate actual independent split for every trial, preserving sub-ulp
  # sublimation vapour in low part and actual H in EOS.
  def rhs(x):
   vh,ll,_=exact_add(v,low,i-x);t=float(htemp(H,cap,vh,ll,x));r=K.M.radius(x,active,RD);vv=float(np.longdouble(vh)+ll);delta=Pa*p.Rv*vv/(R+p.Rv*vv)-K.M.pressure_eq(t,r);Dm=K.M.D0*(t/273.15)**1.5*K.M.PREF/Pa
   return active*delta/(math.sqrt(2*math.pi*p.Rv*t)/(4*math.pi*r*r*alpha)+p.Rv*t/(4*math.pi*r*Dm)) if alpha else 0.
  f=rhs(i);end=i;complete=False;res0=0.;bound=i
  if f<0 and i>0:
   res0=-i-dt*rhs(0.)
   if res0>=0:end=0.;complete=True
   else:end=i*brentq(lambda y:y-1-dt*rhs(i*y)/i,0.,1.,xtol=5e-15)
  elif f>0 and i<w:
   # Stable Q49 bracket uses rounded bulk view as numerical upper bound
   # only; explicit finite vapour bound limits the available stock.
   pp=B.local_params(q[j,k],a['d'][j,k],R,cap,Pa/G);eq,_=th.equilibrium(q[j,k:k+1],pp);bound=min(w,max(i,w-eq[0,6]));span=bound-i
   if span>0:end=i+span*brentq(lambda y:y-dt*rhs(i+span*y)/span,0.,1.,xtol=5e-15)
  if new and end==0:continue
  vh,ll,err=exact_add(v,low,i-end);V[j,k]=vh;vl[j,k]=ll;I[j,k]=end
  if new:N[j,k,0]=0.;N[j,k,3]=left;N[j,k,2]=active
  if complete:
   high,lo=F.downsum(free0,active);N[j,k,0]=high;N[j,k,3]=math.fsum((low0,lo));N[j,k,2]=0.
  nerr=math.fsum((float(N[j,k,0]),float(N[j,k,3]),float(N[j,k,2]),-float(free0),-float(low0),-float(oldN)))
  if abs(nerr)>2*np.spacing(max(low0,N[j,k,3]))+np.nextafter(0.,1.):raise ArithmeticError('count compensation residual')
  if end!=i or new:events.append([j,k,i,end,v,low,vh,ll,oldN,N[j,k,2],float(complete),float(new),f,res0,H,err,nerr])
 q=view(q,V,vl,I);check(q,C,V,vl,I,N)
 return q,V,vl,I,N,np.asarray(events).reshape(-1,17)
def heat(q,C,s,V,vl,I,N,z,m,rec,Rs,cp,mode):
 q,a=geom(q,C,z,Rs,cp,V,vl,I);dt=rec[0];Ts,Td,_=K.ground.surface_decode(s,p,A.CS,A.CD);S,mu,_=O.Q133.sun_angles(m,rec);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);gt,op=O.Q133.gas_tau(q,C,a,Ts);M=np.zeros((m.n,2,37,3));ids=np.argwhere(I>0)
 if mode=='cloud':
  r=O.optics_domain(I,N,a['T'],'explicit preheat')
  if len(ids):
   optics=O.getopt();from concurrent.futures import ThreadPoolExecutor
   def one(ij):
    i,j=ij;rr=float(r[i,j]);return i,j,optics.allmom(float(a['T'][i,j]),rr*1e6)*float(N[i,j,2])*np.pi*rr*rr
   with ThreadPoolExecutor(max_workers=3) as pool:
    for i,j,mo in pool.map(one,ids):M[i,j]=mo
 gl,al,olr,sw,cloud,ref=O.full_flux(Ts,a['T'],gt,M,S,mu,alb);ASR=S-ref;frac=C.sum(-1);frac/=frac.sum(1)[:,None];H=A.q95.SENS*(Ts-a['T'][:,0]);Cd=A.q95.COND*(Ts-Td);F0=dt*(.08*sw[:,None]*frac+cloud+al);F0[:,0]+=dt*H;Fs=dt*(.92*sw+gl-H-Cd);Fd=dt*Cd
 out=q.copy();ss=s.copy();out[:,:,4]+=F0;ss[:,1]+=Fs;ss[:,2]+=Fd;out,b=geom(out,C,z,Rs,cp,V,vl,I);A.account(q,a,out,b,z)
 if np.max(abs(F0.sum(1)+Fs+Fd-dt*(ASR-olr)))>1e-6:raise ArithmeticError('explicit heat book')
 return out,ss,dict(ASR=dt*ASR,OLR=dt*olr,rowIds=ids,rows=M[ids[:,0],ids[:,1]] if len(ids) else np.zeros((0,37,3)),gasN=op['N'],gasPr=op['pr'],T=a['T'],Ts=Ts,S=S,mu=mu,alb=alb,gl=gl,al=al,sw=sw,cloudSW=cloud,reflect=ref)
def step(q,C,s,N,Ng,V,vl,I,z,m,rec,opts,mode,Sl=None):
 Rs,cp,om=opts['Rs'],opts['Cps'],opts['omega'];dt=rec[0];Sl=np.zeros(len(q)) if Sl is None else Sl.copy();
 if np.any(Sl<0) or not np.isfinite(Sl).all():raise ValueError('surface low stock')
 N=F.pack(N).copy();Ng=Ng.copy();check(q,C,V,vl,I,N);q0=q.copy()
 qm,C,Vm,lm,Im,md=mix(q,C,V,vl,I,z,m,dt,opts['K'],Rs,cp);ratio=md['mixMass'][:,None]/q0[:,:,0];dp=N[:,0]*ratio[:,0,None]-N[:,1]*ratio[:,1,None];N[:,0]-=dp;N[:,1]+=dp;Nm=N.copy();check(qm,C,Vm,lm,Im,N);fallrate=radius(qm,C,Vm,lm,Im,N,z,Rs,cp,(False,opts['fall']))
 qm,a=geom(qm,C,z,Rs,cp,Vm,lm,Im);f=Im[:,1]*(-np.expm1(-dt*fallrate['rate'][:,1]));packet=np.zeros((m.n,8));packet[:,0]=f;packet[:,5]=f;packet[:,1:4]=f[:,None]*a['u'][:,1];pos=f>0;packet[pos,4]=f[pos]*(th.phase_enthalpy(a['T'][pos,1],'ice',p)+.5*np.sum(a['u'][pos,1]**2,axis=1));qf=qm.copy();qf[:,0]+=packet;qf[:,1]-=packet;If=Im.copy();If[:,0]+=f;If[:,1]-=f;qf,b=geom(qf,C,z,Rs,cp,Vm,lm,If);A.account(qm,a,qf,b,z);nfall=N[:,1,2]*np.divide(f,Im[:,1],out=np.zeros_like(f),where=Im[:,1]>0);N[:,1,2]-=nfall;N[:,0,2]+=nfall;Nf=N.copy();check(qf,C,Vm,lm,If,N)
 qh,s,hd=heat(qf,C,s,Vm,lm,If,N,z,m,rec,Rs,cp,mode);rg=radius(qh,C,Vm,lm,If,N,z,Rs,cp,(opts['settle'],False));ql,s,Vg,lg,Ig,Sl1,gd=ground(qh,C,s,Vm,lm,If,N,z,m,dt,opts['k'],Rs,cp,rg['rate'],Sl);settle=gd['ice_settled'];nsettle=N[:,0,2]*np.divide(settle,If[:,0],out=np.zeros_like(settle),where=If[:,0]>0);N[:,0,2]-=nsettle;Ng+=nsettle;Nl=N.copy();check(ql,C,Vg,lg,Ig,N)
 q,C,Vh,lh,Ih,fd=horizontal(ql,C,z,m,dt,om,Rs,cp,Vg,lg,Ig);Ff=fd['F'];j=np.arange(2)[None,:];l,r=m.l,m.r;don=np.where(Ff>=0,l[:,None],r[:,None]);fn=Ff[:,:,None]*N[don,j]/ql[don,j,0,None];loss=np.zeros_like(N);np.add.at(loss,l,np.maximum(fn,0));np.add.at(loss,r,np.maximum(-fn,0));
 if np.any(dt*loss/m.area[:,None,None]>N*(1+1e-13)):raise ValueError('number donor overdraw')
 N+=dt*B.q84.scat(m,-fn,fn)/m.area[:,None,None];Nh=N.copy();check(q,C,Vh,lh,Ih,N);frozen=q.copy()
 q,Vn,ln,In,N,events=micro(q,C,Vh,lh,Ih,N,z,dt,Rs,cp,opts.get('alpha',1.));end=radius(q,C,Vn,ln,In,N,z,Rs,cp)
 if mode=='cloud':O.optics_domain(In,N,end['T'],'explicit endpoint')
 return q,C,s,N,Ng,Vn,ln,In,dict(surfaceLow0=Sl,surfaceLow1=Sl1,qs=np.stack([q0,qm,qf,qh,ql,frozen]),Vs=np.stack([V,Vm,Vm,Vm,Vg,Vh,Vn]),Ls=np.stack([vl,lm,lm,lm,lg,lh,ln]),Is=np.stack([I,Im,If,If,Ig,Ih,In]),Ns=np.stack([Nm,Nf,Nl,Nh]),mix=md['mixMass'],mixN=dp,fall=f,fallN=nfall,fallPacket=packet,settle=settle,settleN=nsettle,numberFace=fn,FX=fd['FX'],F=fd['F'],St=fd['St'],lowFace=fd['lowFace'],ASR=hd['ASR'],OLR=hd['OLR'],events=events,**{'opt_'+key:v for key,v in hd.items() if key not in ('ASR','OLR')},**{'end_'+key:v for key,v in end.items()},**{'fall_'+key:v for key,v in fallrate.items()},**{'ground_'+key:v for key,v in rg.items()},**{'groundFlow_'+key:v for key,v in gd.items()})
