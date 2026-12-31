"""Independent Q157 physical ledger replay plus strict Q163 mantle / finite sublimation checks."""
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
 expected=L['iceExpected'];represented=L['iceRepresented'];ck((expected>0)==(represented>0));ck(L['icePacketError']<=L['icePacketTolerance'])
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
for c in R['cases']:
 meta=next(a for a in q146['cases'] if a['name']==c['source']);refs=[]
 for f in c['sourceFiles']:
  path=D/f['path'];ck(hashlib.sha256(path.read_bytes()).hexdigest()==f['sha256']);refs.append(np.load(path))
 x=refs[0];q,C,s,N,Ng,z,Rs,Cps=[x[k].copy() for k in ('q0','C0','s0','N0','Ng0','z','Rs','Cps')]
 opts=dict(q133['cases'][int(meta['source'].split('-')[-1].split('.')[0])],Rs=Rs,Cps=Cps,alpha=c['alpha'])
 old=[a.copy() for a in (q,C,s,N,Ng)];N=pack(N);last=None
 for j,rec in enumerate(c['records']):
  pre=[a.copy() for a in (q,C,s,N,Ng)];q,C,s,N,Ng,L=step(q,C,s,N,Ng,z,m,rec,opts,c['mode']);audit(pre,(q,C,s,N,Ng),L,rec,opts,c['mode'],z);mantleaudit(L,q,C,N,rec,opts,z)
  digest=lambda ar:hashlib.sha256(b''.join(np.asarray(a,dtype='<f8').tobytes() for a in ar)).hexdigest();ck(digest((q,C,s,N,Ng))==c['physicalDigest'][j]);oldout=Q.step(*old,z,m,rec,opts,c['mode']);old=list(oldout[:5]);ck(digest(old)==c['stats'][j]['oldDigest'])
  oldI=ice(old[0]);orp=np.where((oldI>0)&(old[3][:,:,2]==0),oldI,0.);ck(np.count_nonzero(orp)==c['stats'][j]['oldOrphanRows']);close(W@orp.sum(1),c['stats'][j]['oldGlobalOrphanKg']);ck(np.sum(L['mantleLedger'][:,7])==c['stats'][j]['completeEvents'])
  if c['name']=='zero':ck(digest(old)==digest((q,C,s,N[:,:,:3],Ng)));ck(not np.any(N[:,:,3]))
  last=L
 for fr in c['files']:
  f=P/fr['name'];ck(hashlib.sha256(f.read_bytes()).hexdigest()==fr['sha256']);ck(f.stat().st_size==fr['bytes']<=800000);x=np.load(f)
  for k,v in last.items():ck(x[k]==v)
  for a,k in zip((q,C,s,N,Ng),('q','C','s','N','Ng')):ck(x[k]==a)
  ck(x['oldOrphan']==orp);ck(x['oldIce']==oldI);ck(x['oldN']==old[3])
 metrics[c['name']]=dict(replayedSteps=c['acceptedSteps'],completeEvents=sum(t['completeEvents'] for t in c['stats']),oldFinalOrphans=c['stats'][-1]['oldOrphanRows'])
# Exact Q156 trace; only known I/N/T/P. Fractional population is not
# integer particle; no reconstructed q/s or missing vapour/enthalpy.
t=R['trace'];f=D/t['source'];ck(hashlib.sha256(f.read_bytes()).hexdigest()==t['sourceSHA']);a=json.loads(f.read_text())['heldfastresume']['opticalCandidates'][0];ck(a==t['actual']);i=a['iceKgM2'];n=a['activeNPerM2'];rr=(RD**3+i/(4*math.pi/3*917*n))**(1/3);close(rr,t['derivedRadiusM'],scale=1e-8);close(n*m.area[a['cell']],t['representedNumber']);close(i*m.area[a['cell']],t['iceKg']);ck(0<t['representedNumber']<1);ck(rr>100e-6);ck(not t['opticalDomainAccepted'])
# The fixed trace is a scalar support control, not a reconstruction of its
# missing total W/H. Explicitly exercise representability in isolation.
qtest=np.zeros((1,2,8));ntest=np.zeros((1,2,3));qtest[0,1,5]=i;ntest[0,1,2]=n;exact_support(qtest,ntest,'fractional continuum');ck(ntest[0,1,2]==n)
neg=[]
def reject(fn):
 try:fn()
 except RepresentationGuard as ex:neg.append(ex.detail);ck(True)
 else:raise AssertionError('expected strict representation guard')
bad=qtest.copy();bad[0,1,5]=1.;bad[0,1,6]=1.-i;ck(bad[0,1,6]==1.);reject(lambda:exact_support(bad,ntest,'sub-ulp trace cannot be represented'))
badn=ntest.copy();badn[0,1,2]=0.;reject(lambda:exact_support(qtest,badn,'positive ice without number'))
# Actual old rounded-away release scale must be retained exactly in high/low pair.
a=12585324.211749045;b=1.529613787837531e-16;hi,lo=downsum(a,b);ck(hi==a);ck(lo==b);ck(math.fsum((hi,lo,-a,-b))==0.)
# Alpha zero no artificial release or creation in actual accepted atmosphere.
x=np.load(P/'above-last.npz');q,C,N=x['q'],x['C'],x['N'];q1,N1,ev,l=micro(q,C,x['z'],N,100,x['Rs'],x['Cps'],alpha=0.);ck(q1==q);ck(N1==N);ck(len(ev)==len(l)==0)
for f,sha in json.loads((P/'sources.json').read_text()).items():ck(hashlib.sha256((D/f).read_bytes()).hexdigest()==sha)
ck(hashlib.sha256((P/'model.py').read_bytes()).hexdigest()==R['modelSHA'])
out=dict(assertions=count,maxScaledDifference=worst,cases=metrics,strictRepresentationRejections=neg);(P/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
