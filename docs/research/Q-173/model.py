"""Finite two-layer local size-resolved optical feedback. No horizontal transport."""
from pathlib import Path
import numpy as np, math, sys, importlib.util, json, hashlib, subprocess
from dataclasses import replace
from types import SimpleNamespace
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
B=load('q173_q161',D/'Q-161/model.py');O=load('q173_q167',D/'Q-167/model.py');Q=B.Q;C=Q.q114;p=B.p
# Verify source cache exactly; no raw data included.
for k,v in json.load(open(D/'Q-144/results.json'))['dataHashes'].items():
 assert O.O.sha(O.O.CACHE/k)==v

def forcing(seconds,dt,day,t0):
 js="import {orbit,OB,DAY} from "+json.dumps((D/'Q-11/energy/thermal.mjs').as_uri())+";const [sec,dt,d,t0]=process.argv.slice(1).map(Number);let r=[];for(let t=0;t<sec;){let h=Math.min(dt,sec-t),tm=t0+t+h/2,o=orbit(d+tm/DAY);r.push([h,tm,o.ls,o.swNormal,OB]);t+=h;}console.log(JSON.stringify(r));"
 return np.array(json.loads(subprocess.check_output(['node','--input-type=module','-e',js,str(seconds),str(dt),str(day),str(t0)])))

def moments(q,I,N,enabled=True):
 m,r=B.validate(q,I,N);M=np.zeros((2,37,3));per=np.zeros((2,I.shape[1],37,3))
 # Explicit Q155 guard on every actual positive cohort; pure optical guard independent.
 for j,k in zip(*np.where(I>0)):
  rr=float(r[j,k]*1e6);tt=float(m['T'][j])
  if not .8<=rr<=250 or not 160<=tt<=270:raise ValueError('Q167 conditional broadband domain')
  if enabled:per[j,k]=O.allmom(tt,rr)*N[j,k]*np.pi*r[j,k]**2;M[j]+=per[j,k]
 return M,per

def heat(q,s,I,N,xyz,record,cloud):
 q=q.copy();s=s.copy();dt,tm,ls,snormal,ob=record;m=Q.geometry(q);Ts,Td,_=C.ground.surface_decode(s[None],p,C.CS,C.CD);Ts=float(Ts[0]);Td=float(Td[0]);S=float(C.q101.q83.sun(SimpleNamespace(xyz=xyz[None]),record)[0]);mu=S/snormal;lat=math.degrees(math.asin(xyz[2]));alb=(.2 if lat>=50 else .3 if lat<=-50 else .23)
 M,per=moments(q,I,N,cloud);flux=O.flux_moments(Ts,m['T'],q,M,S,mu,alb);h=C.q95.SENS*(Ts-m['T'][0]);c=C.q95.COND*(Ts-Td);F=dt*(flux[1:3]+flux[5:7]);F[0]+=dt*h;Fs=dt*(flux[0]+flux[4]-h-c);Fd=dt*c;q[:,4]+=F;s[1]+=Fs;s[2]+=Fd
 external=dt*(S-flux[7]-flux[3]);err=float(F.sum()+Fs+Fd-external)
 if abs(err)>1e-6:raise ArithmeticError('Q114 TOA heat book')
 C.ground.surface_decode(s[None],p,C.CS,C.CD);B.validate(q,I,N)
 return q,s,dict(M=M,per=per,flux=flux,forcing=np.array([S,mu,alb,Ts,Td,*m['T'],*m['P']]),heat=np.r_[F,Fs,Fd,dt*h,dt*c,external,err])

def ground_exchange(q,s,xyz,rad,dt):
 # Q114's actual Q45 exchange kernel, with only phase replaced by the
 # Q137 finite frozen-caloric inversion. Q161 already settled separately.
 G=C.ground;pp=C.col.q55.layer_params(q,p)[0];m=SimpleNamespace(n=1,xyz=xyz[None],radius=rad,area=np.ones(1))
 def frozen(a,pp):
  S=a[:,0];D=S-a[:,5];I=a[:,5]-a[:,6]-a[:,7];H=a[:,4]-.5*np.sum(a[:,1:4]**2,axis=1)/S
  if np.any(a[:,7]>1e-12) or np.any(I< -1e-12):raise ValueError('frozen ice only')
  T=np.array([B.micro.temp(float(h),float(d),float(w),max(0.,float(i))) for h,d,w,i in zip(H,D,a[:,5],I)]);return a.copy(),T
 original=G.phase
 try:
  G.phase=frozen;low,ss,flow=G.exchange(q[:1],s[None],m,pp,dt,C.CS,C.CD,3e-7,0.)
 finally:G.phase=original
 a=q.copy();a[0]=low[0];b=ss[0];return a,b,np.array([float(flow['grant'][0]),float(flow['vapour_energy'][0])])

def run(q,s,N0,U0,Ng0,z,xyz,rad,alpha,records,variance,bins,cloud=True):
 q=q.copy();s=s.copy();I,N=B.init(q,N0,variance,bins);U=U0.copy();Ng=np.zeros(I.shape[1]);totalN=N.sum()+U.sum()+Ng0;initial=Q.book(q,s,z,xyz,rad);t=0.;energy=0.;archive={k:[] for k in ('q','s','I','N','U','Ng','hist','res','preHeatQ','preHeatS','preHeatI','preHeatN','M','per','flux','forcing','heat','record','flow')};reason=None
 def snap():
  m=Q.geometry(q);Ts,Td,L=C.ground.surface_decode(s[None],p,C.CS,C.CD);book=Q.book(q,s,z,xyz,rad)-initial;book[2]-=energy
  for k,v in dict(q=q,s=s,I=I,N=N,U=U,Ng=Ng,hist=np.r_[t,*m['T'],*m['P'],Ts[0],Td[0],L[0],I.sum(axis=1),q[:,6],B.moments(I,N).ravel(),energy],res=np.r_[book,N.sum()+U.sum()+Ng.sum()+Ng0-totalN]).items():archive[k].append(v.copy())
 snap()
 for rec in records:
  ds=rec[0]
  try:
   B.validate(q,I,N);a,i,n,u,di,rel1=B.phase(q,I,N,U,ds/2,alpha);a,b,i,n,ng,F,Fn,vel,Re=B.settle(a,s,i,n,Ng,xyz,rad,ds,True)
   pre=[x.copy() for x in (a,b,i,n)];a,b,led=heat(a,b,i,n,xyz,rec,cloud)
   a,b,ex=ground_exchange(a,b,xyz,rad,ds);B.validate(a,i,n);a,i,n,u,dj,rel2=B.phase(a,i,n,u,ds/2,alpha,True);B.validate(a,i,n)
  except (ValueError,ArithmeticError) as e:reason=str(e);break
  q,s,I,N,U,Ng=a,b,i,n,u,ng;t+=ds;energy+=led['heat'][-2]
  for k,v in zip(('preHeatQ','preHeatS','preHeatI','preHeatN'),pre):archive[k].append(v)
  for k,v in led.items():archive[k].append(v)
  archive['record'].append(rec);archive['flow'].append(np.r_[ds,di.ravel(),dj.ravel(),rel1.ravel(),rel2.ravel(),F.ravel(),Fn.ravel(),vel.ravel(),Re.ravel(),ex])
  snap()
 return {k:np.asarray(v) for k,v in archive.items()},reason
