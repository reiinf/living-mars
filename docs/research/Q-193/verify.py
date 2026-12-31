"""Independent finite half-step donor, V/I, number, phase and macro checks.
Full deterministic replay; no use of solver's internal check() for audits.
"""
from experiment import *
from scipy.optimize import brentq
from scipy.interpolate import RegularGridInterpolator
count=0;worst=0.;metrics={}
def ck(x):
 global count
 a=np.asarray(x);count+=a.size;assert np.all(a)
def close(a,b,tol=3e-12,scale=1.,label=''):
 global worst
 a,b=np.asarray(a),np.asarray(b);r=abs(a-b)/np.maximum(scale,np.maximum(abs(a),abs(b)));worst=max(worst,float(r.max(initial=0)))
 if np.any(r>tol):raise AssertionError((label,float(r.max()),float(abs(a-b).max())))
 ck(r<=tol)
def thermal(a,opts):
 q,C,s,N,Ng,V,vl,I,Sl=a;Rs,cp=opts['Rs'],opts['Cps'];d=C.sum(-1);R=C@Rs;cap=C@cp;H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/q[:,:,0];w=V.astype(np.longdouble)+vl+I
 # Solve independent quadratic caloric root with stable linear estimate and
 # scalar Newton correction; no use of X.htemp. Check total enthalpy residual.
 aa=(cap+p.cpv*w);ref=(p.vapour_offset+p.href)*w;T=(H-ref+I*p.Rv*5723.265)/aa
 for _ in range(7):
  f=aa*T+ref-I*p.Rv*(5723.265+3.53068*T-.00728332*T*T)-H
  T-=f/(aa-I*p.Rv*(3.53068-2*.00728332*T))
 close(aa*T+ref-I*p.Rv*(5723.265+3.53068*T-.00728332*T*T),H,tol=1e-14)
 P=np.column_stack((q[:,:,0].sum(1),q[:,1,0]))*G;gas=d+V+vl;Rg=(R+p.Rv*(V+vl))/gas;Cp=(cap+p.cpv*(V+vl))/gas
 ck((I>0)==(N[:,:,2]>0));ck(np.logical_and(T>=p.Tmin,T<=p.Tmax));ck(np.logical_and(I>=0,V>=0));ck(vl>=0);ck(N>=0);ck(Ng>=0);ck(Sl>=0)
 close(q[:,:,5],w,tol=1e-12,scale=1e-22);close(q[:,:,0],d+w,tol=1e-12)
 return T,P,Rg,Cp,H
def local(a,b,z,opts,energy=True):
 q,C,s,N,Ng,V,vl,I,Sl=a;qn,Cn,sn,Nn,Ngn,Vn,vln,In,Sln=b
 ck(C==Cn)
 for j in range(len(q)):
  e=math.fsum((*Vn[j],*vln[j],*In[j],sn[j,0],Sln[j],*(-V[j]),*(-vl[j]),*(-I[j]),-s[j,0],-Sl[j]))
  close(e,0.,tol=2e-15,scale=max(1.,sum(V[j])+sum(I[j])+s[j,0]),label='explicit local water')
  n=math.fsum((*Nn[j].ravel(),Ngn[j],*(-N[j].ravel()),-Ng[j]));close(n,0.,tol=3e-15,scale=max(1.,N[j].sum()+Ng[j]),label='local count')
 if energy:
  e0=q[:,:,4].astype(np.longdouble).sum(1)+G*z*(q[:,:,0].astype(np.longdouble).sum(1)+s[:,0])+s[:,1]+s[:,2]
  e1=qn[:,:,4].astype(np.longdouble).sum(1)+G*z*(qn[:,:,0].astype(np.longdouble).sum(1)+sn[:,0])+sn[:,1]+sn[:,2]
  close(e0,e1,tol=2e-14,scale=1.,label='local energy')
def half(a,b,L,z,opts):
 q,C,s,N,Ng,V,vl,I,Sl=a;mid=L['mid'];qm,_,sm,Nm,Ngm,Vm,lm,Im,Slm=mid;qn,_,sn,Nn,Ngn,Vn,vln,In,Sln=b;dt=L['dt'];g=L['ground'];f=L['fall'];settle=g['ice_settled']
 for a0,tag,layer,flow,Et in [(a,'fallrate',1,f,L['packet'][:,4]),(mid,'groundrate',0,settle,g['condensate_energy'])]:
  qq,CC,ss,NN,NG,VV,LL,II,SL=a0;T,P,Rg,Cpg,H=thermal(a0,opts);r=L[tag];close(T,r['T']);close(P,r['pressure']);close(Rg,r['Rgas']);close(Cpg,r['cpgas']);PI=(CC@opts['Rs']+p.Rv*(VV+LL))*T;factor=P/PI;close(factor,r['factor']);close(r['rate'],factor*r['velocity']);rr=np.zeros_like(II);k=II>0;rr[k]=(RD**3+II[k]/(4*math.pi/3*917*NN[:,:,2][k]))**(1/3);close(rr,r['radius'],scale=1e-8,tol=1e-10)
  close(flow,II[:,layer]*(-np.expm1(-dt*r['rate'][:,layer])),scale=1e-22,tol=1e-10);u=qq[:,layer,1:4]/qq[:,layer,0,None]
  hi=p.vapour_offset+p.href+p.cpv*T[:,layer]-p.Rv*(5723.265+3.53068*T[:,layer]-.00728332*T[:,layer]**2);close(Et,flow*(hi+.5*np.sum(u*u,axis=1)),tol=1e-9,scale=1e-12)
  for i in np.flatnonzero(k[:,layer]):
   j=layer;mu=Q.D155.vmu(T[i,j]);rho=P[i,j]/(Rg[i,j]*T[i,j]);lam=mu/P[i,j]*math.sqrt(math.pi*Rg[i,j]*T[i,j]/2);kn=lam/(2*rr[i,j]);sl=1+kn*(2.514+.8*math.exp(-.55/kn));v=r['velocity'][i,j];re=rho*2*rr[i,j]*v/mu;fg=4*math.pi/3*rr[i,j]**3*(917-rho)*G;fd=3*math.pi*mu*2*rr[i,j]*v*(1+.15*re**.687)/sl;close(fd/fg,1,tol=1e-10);ck(kn<=1 and re<=10)
 ck(V==Vm);ck(vl==lm);ck(s==sm);ck(Sl==Slm)
 out=I.copy();out[:,0]+=f;out[:,1]-=f;close(out,Im,tol=1e-12,scale=1e-22);out=Im.copy();out[:,0]-=settle;close(out,In,tol=1e-12,scale=1e-22)
 nf=N[:,1,2]*np.divide(f,I[:,1],out=np.zeros_like(f),where=I[:,1]>0);close(nf,L['fallN'],scale=1e-20);n=N.copy();n[:,1,2]-=nf;n[:,0,2]+=nf;close(n,Nm,scale=1e-20)
 ns=Nm[:,0,2]*np.divide(settle,Im[:,0],out=np.zeros_like(f),where=Im[:,0]>0);close(ns,L['settleN'],scale=1e-20);n=Nm.copy();n[:,0,2]-=ns;close(n,Nn,scale=1e-20);close(Ngm+ns,Ngn,scale=1e-20)
 for i in range(len(q)):
  e=math.fsum((Vn[i,0],vln[i,0],-Vm[i,0],-lm[i,0],g['grant'][i]));ck(abs(e)<=2*np.spacing(vln[i,0])+np.nextafter(0.,1.))
  e=math.fsum((sn[i,0],Sln[i],-sm[i,0],-Slm[i],-settle[i],-g['grant'][i]));ck(abs(e+g['surfaceRoundoff'][i])<=4*np.spacing(max(Sln[i],Slm[i]))+np.nextafter(0.,1.))
 local(a,mid,z,opts);local(mid,b,z,opts)
def phase(a,b,events,z,opts,dt):
 q,C,s,N,Ng,V,vl,I,Sl=a;qn,_,sn,Nn,Ngn,Vn,vln,In,Sln=b;thermal(a,opts);thermal(b,opts);local(a,b,z,opts)
 ck(q[:,:,:5]==qn[:,:,:5]);ck(s==sn);ck(Sl==Sln);ck(Ng==Ngn)
 seen=set()
 for row in events:
  i,j=map(int,row[:2]);seen.add((i,j));oldI,newI,oldV,oldL,newV,newL,on,nn,complete,new,f0,res0,h,verr,nerr=row[2:17]
  ck(oldI==I[i,j]);ck(newI==In[i,j]);ck(oldV==V[i,j]);ck(oldL==vl[i,j]);ck(newV==Vn[i,j]);ck(newL==vln[i,j]);ck(on==N[i,j,2]);ck(nn==Nn[i,j,2])
  e=math.fsum((newV,newL,newI,-oldV,-oldL,-oldI));ck(abs(e)<=2*np.spacing(max(oldI,newI))+2*np.spacing(newL)+np.nextafter(0.,1.))
  nerr=math.fsum((*Nn[i,j],*(-N[i,j])));ck(abs(nerr)<=2*np.spacing(max(Nn[i,j,3],N[i,j,3]))+np.nextafter(0.,1.))
  if complete:ck(oldI>0 and newI==0 and nn==0 and f0<0)
  elif new:ck(oldI==0 and newI>0 and nn>0)
  else:ck(newI>0 and nn==on)
  if f0<0 and oldI>0:
   et,thick,nfev=row[17:20];ck(thick>0 and nfev>0);ck(0<=newI<=oldI);ck(0<=et<=dt if complete else et<0)
 for i,j in np.ndindex(I.shape):
  if (i,j) not in seen:ck(In[i,j]==I[i,j]);ck(Vn[i,j]==V[i,j]);ck(vln[i,j]==vl[i,j]);ck(Nn[i,j]==N[i,j])
base=O.base
def scalar_flux(Ts,T,gt,M,S,mu,alb):
 # Independent scalar Q125 adding using explicit independently derived rank,
 # never Q125/Q167 fixed-gas tau. Q125 physical solver is known verified.
 b=M[:,1:-1];tail=M[:,-1:];ce,cs,cg=np.moveaxis(np.concatenate((b[:,base.q119.q89.idx],b[:,base.q119.OUT],tail),axis=1),-1,0);ext=gt+ce;w=np.divide(cs,ext,out=np.zeros_like(ext),where=ext>0);ga=np.divide(cg,cs,out=np.zeros_like(cs),where=cs>0);t,ww,gg=base.delta(ext,w,ga);R,Tr,Em=base.rt(t,ww,gg,base.MU_LW);BB=base.q119.planck_full(np.r_[Ts,T]);src=Em*BB[1:];U,Dn=base.stack(R,Tr,src,src,.96*BB[0],.04);gl=float((Dn[0]-U[0]).sum());al=np.sum(U[:2]+Dn[1:]-U[1:]-Dn[:2],axis=1);olr=float(U[2].sum())
 if S>0:
  sw=M[:,0];sl=np.array([base.sw_slab(row[0],row[1]/row[0] if row[0]>0 else 0.,row[2]/row[1] if row[1]>0 else 0.,mu) for row in sw]);R,Tr,su,sd,di=sl.T;J=np.array([S*di[1]*di[0],S*di[1],S]);U,Dn=base.stack(R,Tr,su*J[1:],sd*J[1:],alb*J[0],alb);ground=float((1-alb)*(Dn[0]+J[0]));air=U[:2]+Dn[1:]+J[1:]-U[1:]-Dn[:2]-J[:2];ref=float(U[2])
 else:ground=ref=0.;air=np.zeros(2)
 return gl,al,olr,ground,air,ref
def macro(a,L,rec,z,opts):
 dt=rec[0];q,C,s,N,Ng,V,vl,I,Sl=a;qm,Cm,sm,Nm,Ngm,Vm,lm,Im,Slm=L['mixed'];qh,Ch,sh,Nh,Ngh,Vh,lh,Ih,Slh=L['heated'];qa,Ca,sa,Na,Nga,Va,la,Ia,Sla=L['adv'];r=L['mix'][:,None]/q[:,:,0]
 for x,x1 in [(C,Cm),(N,Nm)]:
  de=x[:,0]*r[:,0,None]-x[:,1]*r[:,1,None];out=x.copy();out[:,0]-=de;out[:,1]+=de;close(out,x1,tol=1e-11,scale=1e-20)
 for x,x1 in [(V,Vm),(vl,lm),(I,Im)]:
  de=x[:,0]*r[:,0]-x[:,1]*r[:,1];out=x.copy();out[:,0]-=de;out[:,1]+=de;close(out,x1,tol=1e-10,scale=1e-22)
 T,P,*_=thermal(L['mixed'],opts);md=Cm/A.M;mol=md.sum(-1);mw=(Vm+lm)/A.Mwater();xc=md[:,:,0]/(mol+mw);pr=np.column_stack(((P[:,0]+P[:,1])/2,P[:,1]/2))/100*(xc+(1-xc)*.75)/(.95+.05*.75);h=L['heat'];close(md[:,:,0]*A.q89.NA/1e4,h['gasN']);close(pr,h['gasPr']);close(T,h['T']);ck(h['rowIds']==np.argwhere(Im>0));ck(h['budgetUsed']<=S.BUDGET+1e-18)
 ck(Cm==Ch);ck(Nm==Nh);ck(Vm==Vh);ck(lm==lh);ck(Im==Ih)
 NN=md[:,:,0]*A.q89.NA/1e4;k=10**RegularGridInterpolator((A.q89.TT,np.log(A.q89.PP)),A.q89.K)(np.column_stack((T.ravel(),np.log(pr.ravel()))));gt=np.column_stack((NN.ravel()[:,None]*k,np.zeros((2*len(q),len(base.q119.OUT)+1)))).reshape(len(q),2,-1)
 M=np.zeros((len(q),2,37,3));ids=h['rowIds'].astype(int);M[ids[:,0],ids[:,1]]=h['rows'];lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 for i in range(len(q)):
  vals=scalar_flux(h['Ts'][i],T[i],gt[i],M[i],h['S'][i],h['mu'][i],alb[i]);keys=['gl','al','OLR','sw','cloudSW','reflect']
  for v,k in zip(vals,keys):close(v,h['OLR'][i]/dt if k=='OLR' else h[k][i],tol=1e-9,scale=1.)
 close((qh[:,:,4]-qm[:,:,4]).sum(1)+(sh[:,1]-sm[:,1])+(sh[:,2]-sm[:,2]),h['ASR']-h['OLR'],tol=1e-7,scale=1e4,label='local radiative book')

 f=L['face'];X0=np.concatenate((Ch,Vh[...,None],Ih[...,None],np.zeros_like(Ih)[...,None]),axis=2);net=np.zeros_like(X0);lowNet=np.zeros_like(Ih);num=np.zeros_like(Nh)
 for e,(l,r) in enumerate(zip(m.l,m.r)):
  for k in range(2):
   ff=f['F'][e,k];don=l if ff>=0 else r;den=float(X0[don,k].sum(dtype=np.longdouble)+lh[don,k]);v=ff*X0[don,k]/den;close(v,f['FX'][e,k],scale=1e-20,tol=1e-10);net[l,k]-=v;net[r,k]+=v
   fl=ff*lh[don,k]/den;close(fl,f['lowFace'][e,k],scale=1e-22,tol=1e-10);lowNet[l,k]-=fl;lowNet[r,k]+=fl
   fn=ff*Nh[don,k]/qh[don,k,0];close(fn,L['numberFace'][e,k],scale=1e-10,tol=1e-10);num[l,k]-=fn;num[r,k]+=fn
 a1=X0+dt*net/m.area[:,None,None];close(a1[:,:,7],Ia,scale=1e-22,tol=1e-10);close(a1[:,:,:6],Ca);close(a1[:,:,6].astype(np.longdouble)+lh+dt*lowNet/m.area[:,None],Va.astype(np.longdouble)+la,scale=1e-20,tol=1e-10);close(Nh+dt*num/m.area[:,None,None],Na,scale=1e-10,tol=1e-10)
 bo=book(a,z,opts);bf=book(L['adv'],z,opts);close(bo[:7],bf[:7],tol=2e-14);close(bf[-3]-bo[-3],W@(h['ASR']-h['OLR']),tol=1e-10,scale=1e18);close(bf[-2]-bo[-2],np.sum(dt*f['St'],dtype=np.longdouble),tol=1e-8,scale=1e23);close(bo[-1],bf[-1],tol=2e-15)
def main():
 R=json.loads((P/os.environ.get('Q193_RESULTS','results.json')).read_text());sel=os.environ.get('Q193_CASES');cases=[c for c in R['cases'] if not sel or c['name'] in sel.split(',')]
 for c in cases:
  f,a,z,opts,digest=read(c['source']);ck(sha(f)==c['sourceSHA']);ck(digest==c['openingDigest']);B0=book(a,z,opts);TOA=terrain=0;last=None;records=A.q83.forcing(1000.,c['dt'],opts['age'])[int(800/c['dt']):];ck(np.asarray(records)==np.asarray(c['records']));n0=count
  for j,r in enumerate(records):
   pre=snap(*a);a,L=step(*a[:8],z,m,r,opts,c['mode'],a[8],inner=c['inner'],method=c['method']);macro(pre,L,r,z,opts)
   for sub in L['subs']:
    half(sub['pre'],sub['mid'],sub['L1'],z,opts);phase(sub['mid'],sub['phase'],sub['events'],z,opts,c['inner']);half(sub['phase'],sub['post'],sub['L2'],z,opts)
   ck(dg(a)==c['physicalDigest'][j]);TOA+=W@(L['heat']['ASR']-L['heat']['OLR']);terrain+=np.sum(r[0]*L['face']['St'],dtype=np.longdouble);bf=book(a,z,opts);close(bf[:7],B0[:7],tol=2e-14);close(bf[-1],B0[-1],tol=2e-15);close(bf[-3]-B0[-3],TOA,tol=1e-10,scale=1e18);close(bf[-2]-B0[-2],terrain,tol=1e-8,scale=1e23);last=L
   print(c['name'],j,count,flush=True)
  for fr in c['files']:
   f=P/fr['name'];ck(sha(f)==fr['sha256']);ck(f.stat().st_size==fr['bytes']<=800000);x=np.load(f)
   if 'q' in x.files:
    for v,k in zip(a,('q','C','s','N','Ng','V','vl','I','Sl')):ck(x[k]==v)
   else:
    for k,v in last['heat'].items():ck(x[k]==v)
  metrics[c['name']]=dict(assertions=count-n0,steps=len(records),waterRelative=float(abs(bf[6]-B0[6])/B0[6]),numberRelative=float(abs(bf[-1]-B0[-1])/B0[-1]))
 ck(sha(P/'model.py')==R['modelSHA'])
 for f,h in json.loads((P/'sources.json').read_text()).items():ck(sha(D/f)==h)
 out=dict(assertions=count,maxScaledDifference=worst,cases=metrics);Path(os.environ.get('Q193_VERIFY_OUT',str(P/'verification.json'))).write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
