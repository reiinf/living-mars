"""Independent explicit-split donor/phase/energy audit and exact replay."""
from experiment import *
from scipy.optimize import brentq
count=0;worst=0.;metrics={}
def ck(x):
 global count
 a=np.asarray(x);count+=a.size;assert np.all(a)
def close(a,b,tol=3e-12,scale=1,label=''):
 global worst
 a,b=np.asarray(a),np.asarray(b);r=abs(a-b)/np.maximum(scale,np.maximum(abs(a),abs(b)));worst=max(worst,float(r.max(initial=0)))
 if np.any(r>tol):raise AssertionError((label,float(r.max()),float(abs(a-b).max())))
 ck(r<=tol)
def ice(q):return np.maximum(q[:,:,5]-q[:,:,6],0)
def independent(q,C,V,vl,I,z,Rs,cp):
 d=C.sum(-1);R=C@Rs;cap=C@cp;H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/q[:,:,0];T=np.empty_like(H)
 for i,j in np.ndindex(H.shape):
  w=np.longdouble(V[i,j])+vl[i,j]+I[i,j];ii=I[i,j];base=cap[i,j]+p.cpv*w;ref=(p.vapour_offset+p.href)*w;target=H[i,j]
  fun=lambda t:float(base*t+ref-ii*p.Rv*(5723.265+3.53068*t-.00728332*t*t)-target)
  T[i,j]=float((target-ref)/base) if ii==0 else brentq(fun,p.Tmin,p.Tmax,xtol=1e-12);close(fun(T[i,j]),0,tol=1e-5,scale=1)
 P=np.column_stack((q[:,:,0].sum(1),q[:,1,0]))*G;gas=d+V+vl;Rg=(R+p.Rv*(V+vl))/gas;Cp=(cap+p.cpv*(V+vl))/gas
 return T,P,Rg,Cp,H
base=O.base
def scalar_flux(Ts,T,gt,M,S,mu,alb):
 # Independent scalar Q125 adding using explicit independently derived rank,
 # never Q125/Q167 fixed-gas tau. Q125 physical solver is known verified.
 b=M[:,1:-1];tail=M[:,-1:];ce,cs,cg=np.moveaxis(np.concatenate((b[:,base.q119.q89.idx],b[:,base.q119.OUT],tail),axis=1),-1,0);ext=gt+ce;w=np.divide(cs,ext,out=np.zeros_like(ext),where=ext>0);ga=np.divide(cg,cs,out=np.zeros_like(cs),where=cs>0);t,ww,gg=base.delta(ext,w,ga);R,Tr,Em=base.rt(t,ww,gg,base.MU_LW);BB=base.q119.planck_full(np.r_[Ts,T]);src=Em*BB[1:];U,Dn=base.stack(R,Tr,src,src,.96*BB[0],.04);gl=float((Dn[0]-U[0]).sum());al=np.sum(U[:2]+Dn[1:]-U[1:]-Dn[:2],axis=1);olr=float(U[2].sum())
 if S>0:
  sw=M[:,0];sl=np.array([base.sw_slab(row[0],row[1]/row[0] if row[0]>0 else 0.,row[2]/row[1] if row[1]>0 else 0.,mu) for row in sw]);R,Tr,su,sd,di=sl.T;J=np.array([S*di[1]*di[0],S*di[1],S]);U,Dn=base.stack(R,Tr,su*J[1:],sd*J[1:],alb*J[0],alb);ground=float((1-alb)*(Dn[0]+J[0]));air=U[:2]+Dn[1:]+J[1:]-U[1:]-Dn[:2]-J[:2];ref=float(U[2])
 else:ground=ref=0.;air=np.zeros(2)
 return gl,al,olr,ground,air,ref
def audit(pre,post,L,rec,opts,z):
 q0,C0,s0,N0,Ng0,V0,l0,I0=pre;q,C,s,N,Ng,V,vl,I=post;Rs,cp=opts['Rs'],opts['Cps'];dt=rec[0];qs=L['qs'];Vs=L['Vs'];Ls=L['Ls'];Is=L['Is'];Ns=L['Ns'];ck(Vs[0]==V0);ck(Ls[0]==l0);ck(Is[0]==I0);ck(Is[-1]==I);ck(Vs[-1]==V);ck(Ls[-1]==vl)
 for a in (Vs,Ls,Is,N,Ng):ck(a>=0);ck(np.isfinite(a))
 for a,n in zip([Is[0],Is[1],Is[2],Is[4],Is[5],Is[6]],[N0,*Ns,N]):ck((a>0)==(n[:,:,2]>0))
 # Physical q8 view can obscure sub-ulp I, but independently transported
 # component and count must not turn zero by this representation.
 for i in range(6):
  expected=np.asarray(Vs[i].astype(np.longdouble)+Ls[i]+Is[i],float);close(expected,qs[i,:,:,5],scale=1e-10)
 frac=L['mix'][:,None]/q0[:,:,0]
 for x,a in [(V0,Vs[1]),(l0,Ls[1]),(I0,Is[1])]:
  change=x[:,0]*frac[:,0]-x[:,1]*frac[:,1];out=x.copy();out[:,0]-=change;out[:,1]+=change;close(out,a,scale=1e-22,tol=1e-10)
 Cd=C0[:,0]*frac[:,0,None]-C0[:,1]*frac[:,1,None];Cm=C0.copy();Cm[:,0]-=Cd;Cm[:,1]+=Cd
 fall=Is[1].copy();fall[:,0]+=L['fall'];fall[:,1]-=L['fall'];close(fall,Is[2],scale=1e-22,tol=1e-10);ck(Is[2]==Is[3]);ground=Is[3].copy();ground[:,0]-=L['settle'];close(ground,Is[4],scale=1e-22,tol=1e-10)
 # Independent number packets and ground finite vapour transaction.
 dN=N0[:,0]*frac[:,0,None]-N0[:,1]*frac[:,1,None];close(dN,L['mixN'],scale=1e-20);n=N0.copy();n[:,0]-=dN;n[:,1]+=dN;close(n,Ns[0],scale=1e-20)
 nf=n[:,1,2]*np.divide(L['fall'],Is[1,:,1],out=np.zeros_like(L['fall']),where=Is[1,:,1]>0);close(nf,L['fallN'],scale=1e-20);n[:,1,2]-=nf;n[:,0,2]+=nf;close(n,Ns[1],scale=1e-20)
 ns=n[:,0,2]*np.divide(L['settle'],Is[3,:,0],out=np.zeros_like(L['settle']),where=Is[3,:,0]>0);close(ns,L['settleN'],scale=1e-20);n[:,0,2]-=ns;close(n,Ns[2],scale=1e-20);close(Ng0+ns,Ng,scale=1e-20)
 for i in range(len(q)):
  e=math.fsum((Vs[4,i,0],Ls[4,i,0],-Vs[3,i,0],-Ls[3,i,0],L['groundFlow_grant'][i]));ck(abs(e)<=2*np.spacing(Ls[4,i,0])+np.nextafter(0.,1.))
  e=math.fsum((s[i,0],L['surfaceLow1'][i],-s0[i,0],-L['surfaceLow0'][i],-L['settle'][i],-L['groundFlow_grant'][i]));ck(abs(e+L['groundFlow_surfaceRoundoff'][i])<=4*np.spacing(max(L['surfaceLow1'][i],L['surfaceLow0'][i]))+np.nextafter(0.,1.))
 # Independently verify finite donor mass and H/KE packet at explicit size.
 for tag,idx,layer,key in [('fall',1,1,'fall'),('ground',3,0,'settle')]:
  T,P,Rg,Cpg,H=independent(qs[idx],Cm,Vs[idx],Ls[idx],Is[idx],z,Rs,cp);close(T,L[tag+'_T']);close(P,L[tag+'_pressure']);close(Rg,L[tag+'_Rgas']);close(Cpg,L[tag+'_cpgas']);mass=Is[idx,:,layer]*(-np.expm1(-dt*L[tag+'_rate'][:,layer]));close(mass,L[key],scale=1e-22,tol=1e-10)
  u=qs[idx,:,layer,1:4]/qs[idx,:,layer,0,None];hi=p.vapour_offset+p.href+p.cpv*T[:,layer]-p.Rv*(5723.265+3.53068*T[:,layer]-.00728332*T[:,layer]**2);E=mass*(hi+.5*np.sum(u*u,axis=1));close(E,L['fallPacket'][:,4] if tag=='fall' else L['groundFlow_condensate_energy'],tol=1e-9,scale=1e-10)
  for i in np.flatnonzero(Is[idx,:,layer]>0):
   n=Ns[0 if tag=='fall' else 1,i,layer,2];rr=(RD**3+Is[idx,i,layer]/(4*math.pi/3*917*n))**(1/3);close(rr,L[tag+'_radius'][i,layer],scale=1e-8,tol=1e-10)
   mu=Q.D155.vmu(T[i,layer]);rho=P[i,layer]/(Rg[i,layer]*T[i,layer]);lam=mu/P[i,layer]*math.sqrt(math.pi*Rg[i,layer]*T[i,layer]/2);kn=lam/(2*rr);sl=1+kn*(2.514+.8*math.exp(-.55/kn));v=L[tag+'_velocity'][i,layer];re=rho*2*rr*v/mu;fg=4*math.pi/3*rr**3*(917-rho)*G;fd=3*math.pi*mu*2*rr*v*(1+.15*re**.687)/sl;close(fd/fg,1,tol=1e-10);ck(kn<=1 and re<=10)
 # Shared mass/number face flux for explicit I, high V and low V.
 X=np.concatenate((Cm,Vs[4,:,:,None],Is[4,:,:,None],np.zeros_like(I)[...,None]),axis=2);net=np.zeros_like(X);lowNet=np.zeros_like(I);num=np.zeros_like(N)
 n=Ns[2]
 for e,(l,r) in enumerate(zip(m.l,m.r)):
  for k in range(2):
   ff=L['F'][e,k];don=l if ff>=0 else r;den=float(X[don,k].sum(dtype=np.longdouble)+Ls[4,don,k]);v=ff*X[don,k]/den;close(v,L['FX'][e,k],scale=1e-20,tol=1e-10);net[l,k]-=v;net[r,k]+=v
   fl=ff*Ls[4,don,k]/den;close(fl,L['lowFace'][e,k],scale=1e-22,tol=1e-10);lowNet[l,k]-=fl;lowNet[r,k]+=fl
   fn=ff*n[don,k]/qs[4,don,k,0];close(fn,L['numberFace'][e,k],scale=1e-10,tol=1e-10);num[l,k]-=fn;num[r,k]+=fn
 a=X+dt*net/m.area[:,None,None];close(a[:,:,7],Is[5],scale=1e-22,tol=1e-10);close(a[:,:,:6],C);close(a[:,:,6].astype(np.longdouble)+Ls[4]+dt*lowNet/m.area[:,None],Vs[5].astype(np.longdouble)+Ls[5],scale=1e-20,tol=1e-10);close(n+dt*num/m.area[:,None,None],Ns[3],scale=1e-10,tol=1e-10)
 # Actual explicit kinetic endpoints, water compensation and complete
 # release checked without deriving I from W-V or subtracting high V.
 T,P,Rg,Cpg,H=independent(qs[5],C,Vs[5],Ls[5],Is[5],z,Rs,cp);T1,_,_,_,_=independent(q,C,V,vl,I,z,Rs,cp)
 ck(q[:,:,:5]==qs[5,:,:,:5]);seen=set()
 for row in L['events']:
  i,j=map(int,row[:2]);seen.add((i,j));oldI,newI,oldV,oldL,newV,newL,on,nn,complete,new,f0,res0,h,verr,nerr=row[2:]
  ck(oldI==Is[5,i,j]);ck(newI==I[i,j]);ck(oldV==Vs[5,i,j]);ck(oldL==Ls[5,i,j]);ck(newV==V[i,j]);ck(newL==vl[i,j]);ck(on==Ns[3,i,j,2]);ck(nn==N[i,j,2])
  e=math.fsum((newV,newL,newI,-oldV,-oldL,-oldI));ck(abs(e)<=2*np.spacing(max(oldI,newI))+2*np.spacing(newL)+np.nextafter(0.,1.))
  RR=C[i,j]@Rs;cap=C[i,j]@cp;Pa=P[i,j];active=on if on>0 else nn;alpha=opts['alpha']
  def rhs(x):
   # Independently compute water sum using exact fsum and scalar EOS root.
   vv=math.fsum((oldV,oldL,oldI,-x));w=np.longdouble(vv)+x;fun=lambda t:float((cap+p.cpv*w)*t+(p.vapour_offset+p.href)*w-x*p.Rv*(5723.265+3.53068*t-.00728332*t*t)-h);t=brentq(fun,p.Tmin,p.Tmax,xtol=1e-12);r=(RD**3+x/(4*math.pi/3*917*active))**(1/3);es=math.exp(9.550426-5723.265/t+3.53068*math.log(t)-.00728332*t);eq=es*math.exp(2*.109/(917*p.Rv*t*r));D0=1.654e-5*(t/273.15)**1.5*101325/Pa
   return active*(Pa*p.Rv*vv/(RR+p.Rv*vv)-eq)/(math.sqrt(2*math.pi*p.Rv*t)/(4*math.pi*r*r*alpha)+p.Rv*t/(4*math.pi*r*D0))
  close(rhs(oldI),f0,tol=1e-7,scale=1e-25)
  if complete:
   ck(oldI>0 and newI==0 and nn==0 and res0>=0 and f0<0);close(-oldI-dt*rhs(0.),res0,tol=1e-7,scale=1e-25)
  else:close(newI-oldI,dt*rhs(newI),tol=1e-7,scale=1e-20)
  if complete:ck(oldI>0 and newI==0 and nn==0 and res0>=0 and f0<0)
  elif new:ck(oldI==0 and newI>0 and nn>0)
  else:ck(newI>0 and nn==on)
  countErr=math.fsum((*N[i,j],*(-Ns[3,i,j])));ck(abs(countErr)<=2*np.spacing(max(N[i,j,3],Ns[3,i,j,3]))+np.nextafter(0.,1.))
 for i,j in np.ndindex(I.shape):
  if (i,j) not in seen:ck(I[i,j]==Is[5,i,j]);ck(V[i,j]==Vs[5,i,j]);ck(vl[i,j]==Ls[5,i,j]);ck(N[i,j]==Ns[3,i,j])
 bo=book(q0,C0,s0,N0,Ng0,V0,l0,I0,z,opts,L['surfaceLow0']);bf=book(q,C,s,N,Ng,V,vl,I,z,opts,L['surfaceLow1']);close(bo[:7],bf[:7],tol=2e-14)
 close(bf[-3]-bo[-3],W@(L['ASR']-L['OLR']),tol=1e-10,scale=1e18);close(bf[-2]-bo[-2],np.sum(dt*L['St'],dtype=np.longdouble),tol=1e-8,scale=1e23);close(bo[-1],bf[-1],tol=2e-15)
 # Actual CO2 species column and pressure midpoint independent of ice.
 T,P,*_=independent(qs[2],Cm,Vs[2],Ls[2],Is[2],z,Rs,cp);md=Cm/A.M;mol=md.sum(-1);mw=(Vs[2]+Ls[2])/A.Mwater();xc=md[:,:,0]/(mol+mw);pr=np.column_stack(((P[:,0]+P[:,1])/2,P[:,1]/2))/100*(xc+(1-xc)*.75)/(.95+.05*.75);close(md[:,:,0]*A.q89.NA/1e4,L['opt_gasN']);close(pr,L['opt_gasPr']);ck(L['opt_rowIds']==np.argwhere(Is[2]>0))
 if opts['opt_mode']=='cloud' and len(L['opt_rowIds']):ck(np.all(L['opt_rows'][:,0,0]>0))
 # Independent species-rank interpolation and scalar passive adding.
 from scipy.interpolate import RegularGridInterpolator
 NN=md[:,:,0]*A.q89.NA/1e4;k=10**RegularGridInterpolator((A.q89.TT,np.log(A.q89.PP)),A.q89.K)(np.column_stack((T.ravel(),np.log(pr.ravel()))));gt=np.column_stack((NN.ravel()[:,None]*k,np.zeros((2*len(q),len(base.q119.OUT)+1)))).reshape(len(q),2,-1)
 M=np.zeros((len(q),2,37,3));ids=L['opt_rowIds'].astype(int);M[ids[:,0],ids[:,1]]=L['opt_rows'];lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 for i in range(len(q)):
  vals=scalar_flux(L['opt_Ts'][i],T[i],gt[i],M[i],L['opt_S'][i],L['opt_mu'][i],alb[i]);keys=['gl','al','OLR','sw','cloudSW','reflect']
  for v,k in zip(vals,keys):close(v,L['OLR'][i]/dt if k=='OLR' else L['opt_'+k][i],tol=1e-9,scale=1.)

R=json.loads((P/'results.json').read_text())
for c in R['cases']:
 meta=next(a for a in prior['cases'] if a['name']==c['source']);refs=[]
 for f in c['sourceFiles']:
  path=D/f['path'];ck(hashlib.sha256(path.read_bytes()).hexdigest()==f['sha256']);refs.append(np.load(path))
 x=refs[0];q,C,s,N,Ng,z,Rs,cp=[x[k].copy() for k in ('q0','C0','s0','N0','Ng0','z','Rs','Cps')];N=F.pack(N);V=q[:,:,6].copy();vl=np.zeros_like(V);I=K.ice(q);opts=dict(q133['cases'][int(meta['source'].split('-')[-1].split('.')[0])],Rs=Rs,Cps=cp,alpha=c['alpha'],opt_mode=c['mode'])
 if c['seed']:
  q,seed=seedtrace(q,C,s,N,Ng,V,vl,I,z,opts);ck(seed==c['seed']);ck(q[257,1,5]==q[257,1,6]);ck(I[257,1]>0);ck(N[257,1,2]>0)
 last=None;Sl=np.zeros(len(q))
 for j,rec in enumerate(c['records']):
  pre=[a.copy() for a in (q,C,s,N,Ng,V,vl,I)];q,C,s,N,Ng,V,vl,I,L=step(q,C,s,N,Ng,V,vl,I,z,m,rec,opts,c['mode'],Sl);Sl=L['surfaceLow1'];audit(pre,(q,C,s,N,Ng,V,vl,I),L,rec,opts,z);ck(dg((q,C,s,N,Ng,V,vl,I,Sl))==c['physicalDigest'][j]);last=L
  ck(np.count_nonzero((I>0)&(ice(q)==0))==c['stats'][j]['subUlpIceRows'])
  if c['name']=='zero':ck(I==0);ck(N==0);ck(Ng==0)
 for fr in c['files']:
  f=P/fr['name'];ck(hashlib.sha256(f.read_bytes()).hexdigest()==fr['sha256']);ck(f.stat().st_size==fr['bytes']<=800000);x=np.load(f)
  for k,v in last.items():
   if k in x.files:ck(x[k]==v)
  if 'q' in x.files:
   for a,k in zip((q,C,s,N,Ng,V,vl,I),('q','C','s','N','Ng','V','vl','I')):ck(x[k]==a)
 metrics[c['name']]=dict(replayedSteps=c['acceptedSteps'],subUlpFinal=c['stats'][-1]['subUlpIceRows'])
 # Verify actual trace survives with explicit I and active count, not q8.
 if c['name'] in ('trace','trace_cloud'):ck(np.any((I>0)&(ice(q)==0)&(N[:,:,2]>0)))
a=next(c for c in R['cases'] if c['name']=='trace');b=next(c for c in R['cases'] if c['name']=='trace_cloud');ck(a['physicalDigest']==b['physicalDigest']);ck(b['stats'][0]['maxTau']>0)
# Actual trace optical diagnostic with direct Q167 extended moments and
# independent Q125 scalar adding on supplied actual variable CO2 rank.
to=json.loads((P/'trace-optical.json').read_text());tx=np.load(P/to['file']['name']);ck(hashlib.sha256((P/to['file']['name']).read_bytes()).hexdigest()==to['file']['sha256']);ck(to['actualRadius']>100e-6);ck(to['maxTau']>0);rr=to['actualRadius'];mom=O.getopt().allmom(to['actualT'],rr*1e6)*to['actualNumber']*np.pi*rr*rr;close(mom,tx['M'][0,1],tol=1e-12,scale=1e-25);vv=scalar_flux(tx['Ts'][0],tx['T'][0],tx['gt'][0],tx['M'][0],tx['S'][0],tx['mu'][0],tx['alb'][0]);close(np.concatenate([np.asarray(a).ravel() for a in vv]),tx['trace'],tol=1e-10)
# Scalar exact evaporation-scale addition: no implicit loss to V=1.
tiny=json.loads((D/'Q-156/rejected-candidates.txt').read_text())['heldfastresume']['opticalCandidates'][0]['iceKgM2'];a,b,e=exact_add(1.,0.,tiny);ck(a==1. and b==tiny and e==0.);c,d,e=exact_add(a,b,-tiny);ck(c==1. and d==0. and e==0.)
# Scope/negative tests: unsupported liquid/negative/number mismatch.
qtest=np.load(P/'trace-last.npz');q,C,V,vl,I,N=[qtest[k].copy() for k in ('q','C','V','vl','I','N')];neg=[]
def reject(fun,phrase):
 try:fun()
 except ValueError as ex:ck(phrase in str(ex));neg.append(str(ex))
 else:raise AssertionError(phrase)
a=I.copy();a[0,0]=-1;reject(lambda:check(q,C,V,vl,a,N),'positive explicit')
a=N.copy();ij=np.argwhere(I>0)[0];a[ij[0],ij[1],2]=0.;reject(lambda:check(q,C,V,vl,I,a),'support mismatch')
reject(lambda:exact_add(1.,0.,-2.),'negative explicit')
for f,sha0 in json.loads((P/'sources.json').read_text()).items():ck(hashlib.sha256((D/f).read_bytes()).hexdigest()==sha0)
ck(hashlib.sha256((P/'model.py').read_bytes()).hexdigest()==R['modelSHA'])
out=dict(assertions=count,maxScaledDifference=worst,cases=metrics,rejections=neg);(P/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
