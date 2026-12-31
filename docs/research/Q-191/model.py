"""Symmetric finite phase/sedimentation split and bounded ground arrival lineage."""
from pathlib import Path
import math,sys,importlib.util,json
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
A=load('q191_185',D/'Q-185/model.py');K=A.K;L=A.L;B=A.B;Q=A.Q;C=A.C;p=B.p
# A's own Q161 callback already uses exact Q179.
def lineage_exchange(v,s_before,x):
 """Passive label: exact admissible mixed-stock interval and explicit perfect-mix sensitivity.
 v=[arrivals, minSurvivor, maxSurvivor, mixedSurvivor, cumulativeEvap].
 No assumption on which water evaporates for interval.
 """
 v=v.copy()
 if x<0:
  e=-x;assert e<=s_before+1e-12
  v[1]=max(0.,v[1]-e);v[2]=min(v[2],max(0.,s_before-e));v[3]*=max(0.,1-e/s_before) if s_before>0 else 0.;v[4]+=e
 if not 0<=v[1]<=v[3]+1e-14 or not v[3]<=v[2]+1e-14:raise ArithmeticError('lineage interval')
 return v
def lineage_arrival(v,x):
 if x<0:raise ValueError('arrival nonnegative')
 v=v.copy();v[:4]+=x;return v

def run(q,s,N0,U0,Ng0,z,xyz,rad,alpha,records,dt,variance,bins,mode,archive_heat=None,order='symmetric'):
 q=q.copy();s=s.copy();I,N=B.init(q,N0,variance,bins);U=U0.copy();Ng=np.zeros(I.shape[1]);totalN=N.sum()+U.sum()+Ng0;initial=Q.book(q,s,z,xyz,rad);t=0.;energy=0.;label=np.zeros(5);step=0
 out={k:[] for k in ('q','s','I','N','U','Ng','hist','res','flow','events','lineage','lineageOps','heat','M','per','flux','forcing','preHeatQ','preHeatS','preHeatI','preHeatN','record')};reason=None;V=B.validate
 def snap():
  m=Q.geometry(q);Ts,Td,Lf=C.ground.surface_decode(s[None],p,C.CS,C.CD);book=Q.book(q,s,z,xyz,rad)-initial;book[2]-=energy
  if label[2]>s[0]+1e-12:raise ArithmeticError('lineage exceeds finite surface stock')
  for k,v in dict(q=q,s=s,I=I,N=N,U=U,Ng=Ng,hist=np.r_[t,*m['T'],*m['P'],Ts[0],Td[0],Lf[0],I.sum(axis=1),q[:,6],B.moments(I,N).ravel(),energy],res=np.r_[book,N.sum()+U.sum()+Ng.sum()+Ng0-totalN],lineage=label).items():out[k].append(v.copy())
 snap()
 for k,rec in enumerate(records):
  if mode=='held':
   H=archive_heat['heat'][k];M=archive_heat['M'][k];per=archive_heat['per'][k];flux=archive_heat['flux'][k];fr=archive_heat['forcing'][k];pre=[archive_heat[x][k] for x in ('preHeatQ','preHeatS','preHeatI','preHeatN')]
  else:
   pre=[x.copy() for x in (q,s,I,N)];_,_,led=K.heat(q,s,I,N,xyz,rec,True);H=led['heat'];M=led['M'];per=led['per'];flux=led['flux'];fr=led['forcing']
  for name,v in zip(('preHeatQ','preHeatS','preHeatI','preHeatN'),pre):out[name].append(v)
  for name,v in dict(heat=H,M=M,per=per,flux=flux,forcing=fr,record=rec).items():out[name].append(v)
  elapsed=0.
  while elapsed<rec[0]-1e-9:
   ds=min(dt,rec[0]-elapsed);share=ds/rec[0];lb=label.copy()
   try:
    # Symmetric heat/ground/fall/phase/fall/ground/heat is a distinct composition
    # vs Q185 phase-first. No additional rate, all finite old operators.
    b=q.copy();c=s.copy();i=I.copy();n=N.copy();u=U.copy();ng=Ng.copy();V(b,i,n)
    b[:,4]+=.5*share*H[:2];c[1]+=.5*share*H[2];c[2]+=.5*share*H[3];V(b,i,n)
    s0=float(c[0]);b,c,ex1=K.ground_exchange(b,c,xyz,rad,ds/2);lb=lineage_exchange(lb,s0,float(ex1[0]));V(b,i,n)
    b,c,i,n,ng,F1,Fn1,vel1,Re1=B.settle(b,c,i,n,ng,xyz,rad,ds/2,True);lb=lineage_arrival(lb,float(F1[0].sum()));V(b,i,n)
    # Reverse scalar bin ordering on alternate full phase substeps. This is
    # a symmetric phase-centered splitting of transfer; not a simultaneous N-bin solver.
    b,i,n,u,di,rel,e=A.phase_event(b,i,n,u,ds,alpha,bool(step%2));V(b,i,n)
    b,c,i,n,ng,F2,Fn2,vel2,Re2=B.settle(b,c,i,n,ng,xyz,rad,ds/2,True);lb=lineage_arrival(lb,float(F2[0].sum()));V(b,i,n)
    s1=float(c[0]);b,c,ex2=K.ground_exchange(b,c,xyz,rad,ds/2);lb=lineage_exchange(lb,s1,float(ex2[0]));V(b,i,n)
    b[:,4]+=.5*share*H[:2];c[1]+=.5*share*H[2];c[2]+=.5*share*H[3];V(b,i,n);C.ground.surface_decode(c[None],p,C.CS,C.CD)
   except (ValueError,ArithmeticError) as e0:reason=str(e0);break
   q,s,I,N,U,Ng,label=b,c,i,n,u,ng,lb;t+=ds;elapsed+=ds;energy+=share*H[-2];step+=1
   out['flow'].append(np.r_[ds,di.ravel(),rel.ravel(),F1.ravel(),Fn1.ravel(),F2.ravel(),Fn2.ravel(),vel1.ravel(),Re1.ravel(),vel2.ravel(),Re2.ravel(),ex1,ex2])
   out['events'].append(e);out['lineageOps'].append([s0,ex1[0],F1[0].sum(),F2[0].sum(),s1,ex2[0]]);snap()
  if reason:break
 return {k:np.asarray(v) for k,v in out.items()},reason
