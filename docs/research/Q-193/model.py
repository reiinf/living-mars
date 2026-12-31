"""Finite phase-centred subcycles on actual variable EOS and explicit V/I stock.
Macro mix/heat/horizontal then symmetric settling/ground and microphysics.
"""
from pathlib import Path
import math,sys,importlib.util,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
E=load('q193_q187',D/'Q-187/model.py');S=E.S;X=E.X;O=E.O;F=E.F;Q=E.Q;K=E.K;B=E.B;A=E.A;p=E.p;G=E.G;RD=E.RD
def snap(q,C,s,N,Ng,V,vl,I,Sl):
 return tuple(x.copy() for x in (q,C,s,N,Ng,V,vl,I,Sl))
def settle(q,C,s,N,Ng,V,vl,I,Sl,z,m,dt,opts):
 Rs,cp=opts['Rs'],opts['Cps'];N=N.copy();Ng=Ng.copy()
 q,a=X.geom(q,C,z,Rs,cp,V,vl,I);r=S.radius(q,C,V,vl,I,N,z,Rs,cp,(False,opts['fall']))
 f=I[:,1]*(-np.expm1(-dt*r['rate'][:,1]));packet=np.zeros((m.n,8));packet[:,0]=packet[:,5]=f;packet[:,1:4]=f[:,None]*a['u'][:,1];pos=f>0
 packet[pos,4]=f[pos]*(X.th.phase_enthalpy(a['T'][pos,1],'ice',p)+.5*np.sum(a['u'][pos,1]**2,axis=1))
 qf=q.copy();qf[:,0]+=packet;qf[:,1]-=packet;If=I.copy();If[:,0]+=f;If[:,1]-=f
 qf,b=X.geom(qf,C,z,Rs,cp,V,vl,If);A.account(q,a,qf,b,z)
 nf=N[:,1,2]*np.divide(f,I[:,1],out=np.zeros_like(f),where=I[:,1]>0);N[:,1,2]-=nf;N[:,0,2]+=nf;X.check(qf,C,V,vl,If,N)
 mid=snap(qf,C,s,N,Ng,V,vl,If,Sl);rg=S.radius(qf,C,V,vl,If,N,z,Rs,cp,(opts['settle'],False))
 q,s,V,vl,I,Sl,gd=X.ground(qf,C,s,V,vl,If,N,z,m,dt,opts['k'],Rs,cp,rg['rate'],Sl)
 ns=N[:,0,2]*np.divide(gd['ice_settled'],If[:,0],out=np.zeros_like(f),where=If[:,0]>0);N[:,0,2]-=ns;Ng+=ns;X.check(q,C,V,vl,I,N)
 return (q,C,s,N,Ng,V,vl,I,Sl),dict(mid=mid,dt=dt,fall=f,fallN=nf,packet=packet,fallrate=r,groundrate=rg,settleN=ns,ground=gd)
def step(q,C,s,N,Ng,V,vl,I,z,m,rec,opts,mode,Sl,inner=25.,method='event'):
 Rs,cp,om=opts['Rs'],opts['Cps'],opts['omega'];dt=rec[0]
 if inner<=0 or dt/inner!=int(dt/inner) or method not in ('event','BE'):raise ValueError('inner must divide macro exactly; explicit phase method')
 N=F.pack(N).copy();X.check(q,C,V,vl,I,N)
 q0=q.copy();qm,C,V,vl,I,md=X.mix(q,C,V,vl,I,z,m,dt,opts['K'],Rs,cp);ratio=md['mixMass'][:,None]/q0[:,:,0];dp=N[:,0]*ratio[:,0,None]-N[:,1]*ratio[:,1,None];N[:,0]-=dp;N[:,1]+=dp;X.check(qm,C,V,vl,I,N)
 mixed=snap(qm,C,s,N,Ng,V,vl,I,Sl)
 qh,s,hd=S.heat(qm,C,s,V,vl,I,N,z,m,rec,Rs,cp,mode);heated=snap(qh,C,s,N,Ng,V,vl,I,Sl)
 q,C,V,vl,I,fd=X.horizontal(qh,C,z,m,dt,om,Rs,cp,V,vl,I);Ff=fd['F'];j=np.arange(2)[None,:];l,r=m.l,m.r;don=np.where(Ff>=0,l[:,None],r[:,None]);fn=Ff[:,:,None]*N[don,j]/qh[don,j,0,None];loss=np.zeros_like(N);np.add.at(loss,l,np.maximum(fn,0));np.add.at(loss,r,np.maximum(-fn,0))
 if np.any(dt*loss/m.area[:,None,None]>N*(1+1e-13)):raise ValueError('number donor overdraw')
 N+=dt*B.q84.scat(m,-fn,fn)/m.area[:,None,None];X.check(q,C,V,vl,I,N)
 a=(q,C,s,N,Ng,V,vl,I,Sl);adv=snap(*a);subs=[];micro=E.micro_event if method=='event' else X.micro
 for _ in range(int(dt/inner)):
  pre=snap(*a);a,L1=settle(*a,z,m,inner/2,opts);mid=snap(*a)
  q,C,s,N,Ng,V,vl,I,Sl=a;q,V,vl,I,N,events=micro(q,C,V,vl,I,N,z,inner,Rs,cp,opts.get('alpha',1.))
  a=(q,C,s,N,Ng,V,vl,I,Sl);phase=snap(*a);a,L2=settle(*a,z,m,inner/2,opts)
  subs.append(dict(pre=pre,L1=L1,mid=mid,phase=phase,events=events,L2=L2,post=snap(*a)))
 q,C,s,N,Ng,V,vl,I,Sl=a;end=S.radius(q,C,V,vl,I,N,z,Rs,cp)
 if mode=='cloud':O.optics_domain(I,N,end['T'],'explicit endpoint')
 return a,dict(mixed=mixed,heated=heated,adv=adv,mix=md['mixMass'],mixN=dp,face=fd,numberFace=fn,heat=hd,subs=subs,end=end)
