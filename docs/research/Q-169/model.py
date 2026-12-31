"""Variable-rank Q167 broadband in actual Q163 finite mantle transport.
Explicit independent positive ice ledger retained; q8 representability guard.
"""
from pathlib import Path
import math,sys,importlib.util,types,inspect,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
F=load('q169_q163',D/'Q-163/model.py');Q=F.Q;L=F.L;K=F.K;B=F.B;A=F.A;p=F.p;G=F.G;RD=F.RD;Q133=K.Q;q130=Q133.q130;base=Q133.base
def checkI(q,I,N,stage):
 if I.shape!=q.shape[:2] or np.any(I<0) or not np.isfinite(I).all():raise ValueError('finite independent ice stock')
 rep=K.ice(q);bad=((I>0)!=(N[:,:,2]>0))|((I>0)!=(rep>0))|(abs(I-rep)>64*np.finfo(float).eps*np.maximum(q[:,:,5],I)+np.nextafter(0.,1.))
 if np.any(bad):
  i,j=np.argwhere(bad)[0];raise F.RepresentationGuard(stage,i,j,rep[i,j],N[i,j,2],q[i,j,5],I[i,j])
def optics_domain(I,N,T,stage):
 r=np.zeros_like(I);a=I>0
 if np.any(a&(N[:,:,2]<=0)):raise ValueError('positive optical ice without counted core')
 r[a]=np.cbrt(RD**3+I[a]/(4*np.pi/3*917*N[:,:,2][a])) 
 bad=a&((r<RD*(1-1e-14))|(r>250e-6)|(T<160)|(T>270))
 if np.any(bad):
  i,j=np.argwhere(bad)[0];raise ValueError(f'Q167 optical domain {stage} cell={i} layer={j} radius={r[i,j]:.17g} T={T[i,j]:.17g}')
 return r
def full_flux(Ts,T,gt,M,S,mu,alb):
 """Actual Q167 optical moments, Q125/Q130 passive adding and *supplied*
 Q133 gas rank. No call to fixed-composition q119.gas_tau."""
 n=len(S);b=M[:,:,1:-1];tail=M[:,:,-1:];ce,cs,cg=np.moveaxis(np.concatenate((b[:,:,base.q119.q89.idx],b[:,:,base.q119.OUT],tail),axis=2),-1,0)
 ext=gt+ce;w=np.divide(cs,ext,out=np.zeros_like(ext),where=ext>0);ga=np.divide(cg,cs,out=np.zeros_like(cs),where=cs>0);t,ww,gg=base.delta(ext,w,ga);R,Tr,Em=base.rt(t,ww,gg,base.MU_LW);BB=base.q119.planck_full(np.column_stack((Ts,T)).ravel()).reshape(n,3,-1);src=Em*BB[:,1:];U,Dn=q130.stack(R,Tr,src,src,.96*BB[:,0],.04);gl=(Dn[:,0]-U[:,0]).sum(-1);al=np.sum(U[:,:2]+Dn[:,1:]-U[:,1:]-Dn[:,:2],axis=2);olr=U[:,2].sum(-1)
 if np.any(abs(gl+al.sum(1)+olr)>1e-9):raise ArithmeticError('LW adding book')
 sw=M[:,:,0];ie,sc,g=np.moveaxis(sw,-1,0);ws=np.divide(sc,ie,out=np.zeros_like(sc),where=ie>0);gs=np.divide(g,sc,out=np.zeros_like(g),where=sc>0);day=np.flatnonzero(S>0);ground=np.zeros(n);air=np.zeros((n,2));ref=np.zeros(n)
 if len(day):
  a=q130.sw_slab(ie[day],ws[day],gs[day],mu[day,None]);R,Tt,su,sd,di=np.moveaxis(a,-1,0);Sd=S[day];albedo=alb[day];direct=np.column_stack((Sd*di[:,1]*di[:,0],Sd*di[:,1],Sd));up=su*direct[:,1:];dn=sd*direct[:,1:];U0,D0=q130.stack(R,Tt,up,dn,albedo*direct[:,0],albedo);ground[day]=(1-albedo)*(D0[:,0]+direct[:,0]);air[day]=U0[:,:2]+D0[:,1:]+direct[:,1:]-U0[:,1:]-D0[:,:2]-direct[:,:2];ref[day]=U0[:,2]
 if np.any(abs(ground+air.sum(1)+ref-S)>1e-8):raise ArithmeticError('SW adding book')
 return gl,al,olr,ground,air,ref
OPT=None
def getopt():
 global OPT
 if OPT is None:
  import hashlib
  cache=Path('/tmp/q144-source-cache')
  for name,expected in [('iy11.npz','05ee807a1c5f0c0c5faf7c76cd9a2ffbb00bd1e2c7f63c9a8869fe16ce76c7f0'),('clapp95.npz','83bb7eddd4f42a42958705bb0c30271998bb53815c2c3179953512ef53bdcdd2')]:
   f=cache/name
   if not f.exists() or hashlib.sha256(f.read_bytes()).hexdigest()!=expected:raise ValueError('Q144 pinned source cache unavailable/mismatch')
  OPT=load('q169_q167',D/'Q-167/model.py')
 return OPT
def heat(q,C,s,N,I,z,m,rec,Rs,cp,mode):
 checkI(q,I,N,'preheat independent ice');q,a=K.geom(q,C,z,Rs,cp);dt=rec[0];Ts,Td,_=K.ground.surface_decode(s,p,A.CS,A.CD);S,mu,_=Q133.sun_angles(m,rec);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 # Actual Q133 gas rank even under clear control: per-species actual CO2
 # molecule column and true hydrostatic pressure midpoint.
 gt,op=Q133.gas_tau(q,C,a,Ts);M=np.zeros((m.n,2,37,3));r=np.zeros_like(I);ids=np.argwhere(I>0)
 if mode=='cloud':
  r=optics_domain(I,N,a['T'],'preheat')
  if len(ids):
   O=getopt()
   # Deterministic parallel actual spectral quadrature, no radius clipping,
   # interpolation or omitting trace. Exact row order in output.
   from concurrent.futures import ThreadPoolExecutor
   def one(ij):
    i,j=ij;rr=float(r[i,j]);mom=O.allmom(float(a['T'][i,j]),rr*1e6)*float(N[i,j,2])*np.pi*rr*rr
    return i,j,mom
   with ThreadPoolExecutor(max_workers=3) as pool:
    for i,j,mom in pool.map(one,ids):M[i,j]=mom
 elif mode!='clear':raise ValueError('explicit optical mode')
 gl,al,olr,sw,cloud,ref=full_flux(Ts,a['T'],gt,M,S,mu,alb);ASR=S-ref;frac=C.sum(-1);frac/=frac.sum(1)[:,None];H=A.q95.SENS*(Ts-a['T'][:,0]);Cd=A.q95.COND*(Ts-Td);F0=dt*(.08*sw[:,None]*frac+cloud+al);F0[:,0]+=dt*H;Fs=dt*(.92*sw+gl-H-Cd);Fd=dt*Cd
 if np.max(abs(F0.sum(1)+Fs+Fd-dt*(ASR-olr)))>1e-6:raise ArithmeticError('actual cloudy heat book')
 out=q.copy();ss=s.copy();out[:,:,4]+=F0;ss[:,1]+=Fs;ss[:,2]+=Fd;out,b=K.geom(out,C,z,Rs,cp);K.ground.surface_decode(ss,p,A.CS,A.CD);w,phi,err,_=A.account(q,a,out,b,z)
 if mode=='cloud':optics_domain(I,N,b['T'],'postheat')
 # Diagnostic only, uses Q131 actual mixture geometry and archived measured
 # sample scope, never treats compiled RI as empirical weather validation.
 diag,pos=Q133.scope_diagnosis(q,a,z,m,rec)
 match=int(np.sum(pos&(diag[:,18]==1)&np.all(diag[:,20:27]==1,axis=1)))
 return out,ss,dict(ASR=dt*ASR,OLR=dt*olr,heatW=w,heatPhi=phi,layerHeat=F0,surfaceHeat=Fs,deepHeat=Fd),dict(rowIds=ids,rows=M[ids[:,0],ids[:,1]] if len(ids) else np.zeros((0,37,3)),radius=r,preheatI=I,preheatN=N[:,:,2],preheatT=a['T'],Ts=Ts,mu=mu,S=S,alb=alb,gasCO2N=op['N'],gasPr=op['pr'],gasXC=op['xc'],groundLW=gl,airLW=al,OLR=olr,groundSW=sw,airCloudSW=cloud,reflect=ref,scopeMatches=match)
def step(q,C,s,N,Ng,I,z,m,rec,opts,mode):
 N=F.pack(N);checkI(q,I,N,'opening explicit ice');pk=[];mick=[]
 # Moment heat must receive current postfall count + explicit independent
 # ice. Exact Q151 transaction is cloned once in a private environment.
 def mic(*args,**kwargs):
  q,N,ev,ledger=F.micro(*args,**kwargs);mick.append(ledger);return q,N,ev
 def hcall(qf,C,s,N,q0,qm,vd,f,z,m,rec,Rs,Cps):
  frac=vd['mixMass'][:,None]/q0[:,:,0];mix=I.copy();dp=I[:,0]*frac[:,0]-I[:,1]*frac[:,1];mix[:,0]-=dp;mix[:,1]+=dp;fall=mix.copy();fall[:,0]+=f;fall[:,1]-=f
  checkI(qf,fall,N,'postfall explicit ice')
  qq,ss,hd,diag=heat(qf,C,s,N,fall,z,m,rec,Rs,Cps,mode);pk.append((mix,fall,diag));return qq,ss,hd,None,None
 src=inspect.getsource(L.step);old="K.heat(qf,C,s,z,m,rec,Rs,Cps,'clear','conditional_frozen')";assert src.count(old)==1
 src=src.replace(old,"customheat(qf,C,s,N,q0,qm,vd,f,z,m,rec,Rs,Cps)")
 proxy=types.SimpleNamespace(**dict(vars(K),micro=mic));ns=dict(L.step.__globals__,K=proxy,release=F.release,radii=Q.radii,customheat=hcall);exec(compile(src,'<Q169 actual Q151 private heat hook>','exec'),ns)
 q,C,s,N,Ng,led=ns['step'](q,C,s,N,Ng,z,m,rec,opts,'dynamic')
 # Carry independent ice mass through finite transport using actual donor
 # fractions, not resetting to W-V. At a kinetic row the exact accepted
 # root end becomes new independent mass; no-event rows preserve transport.
 mix,fall,diag=pk[0];qs=led['qs'];Nstates=led['Nstates'];checkI(qs[1],mix,Nstates[1],'mix explicit ice');checkI(qs[2],fall,Nstates[2],'fall explicit ice');checkI(qs[3],fall,Nstates[3],'heat explicit ice')
 ground=fall.copy();ground[:,0]-=led['settle'];checkI(qs[4],ground,Nstates[4],'ground explicit ice')
 Ff=led['F'];j=np.arange(2)[None,:];l,r=m.l,m.r;don=np.where(Ff>=0,l[:,None],r[:,None]);FX=Ff*ground[don,j]/qs[4,don,j,0];net=np.zeros_like(ground);np.add.at(net,l,-FX);np.add.at(net,r,FX);adv=ground+rec[0]*net/m.area[:,None];checkI(led['frozen'],adv,Nstates[5],'advected explicit ice')
 result=adv.copy();ledger=mick[0]
 for row in ledger:
  i,j=map(int,row[:2]);result[i,j]=row[3]
 checkI(q,result,N,'accepted explicit ice')
 if mode=='cloud':
  _,aa=K.geom(q,C,z,opts['Rs'],opts['Cps']);optics_domain(result,N,aa['T'],'end')
 led.update(Istates=np.stack([I,mix,fall,fall,ground,adv,result]),iceFaceExplicit=FX,mantleLedger=ledger,**{'opt_'+key:v for key,v in diag.items()})
 return q,C,s,N,Ng,result,led
