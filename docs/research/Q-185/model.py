"""Finite local event-resolved microphysics plus held or actual refreshed Q173 heating."""
from pathlib import Path
import math,sys,importlib.util,json
import numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
K=load('q185_173',D/'Q-173/model.py');L=load('q185_179',D/'Q-179/model.py');B=K.B;Q=K.Q;C=K.C;p=B.p;micro=B.micro
# This module owns only its loaded Q161 drag callback. Existing repo is unchanged.
B.Q155.drag=L.drag

def phase_event(q,I,N,U,dt,alpha,reverse=False):
 """Existing cohorts under same Q137 kinetic law, integrate radius with exact extinction event.
 Other cohorts frozen per ordered scalar subflow, no equilibrium projection or extra activation.
 """
 q=q.copy();I=I.copy();N=N.copy();U=U.copy();dI=np.zeros_like(I);rel=np.zeros_like(I);event=np.full_like(I,-1.);m=Q.geometry(q)
 for j in range(2):
  d,w,H,Pa=m['d'][j],q[j,5],m['H'][j],m['P'][j];ids=np.flatnonzero(N[j]>0)
  if reverse:ids=ids[::-1]
  for k in ids:
   old=I[j,k];other=I[j].sum()-old;ne=N[j,k];available=max(0.,w-other);r0=B.r0;coef=B.coef*ne;R=(r0**3+old/coef)**(1/3);Rmax=(r0**3+available/coef)**(1/3)
   def amount(r):return coef*max(0.,r**3-r0**3)
   def rhs(t,y):
    # RK internal stages may cross terminal event bracket; evaluate within physical bank,
    # not accepted outside. Final event root is checked and exact mass transferred.
    rr=min(Rmax,max(r0,float(y[0])));ice=min(available,amount(rr));T=micro.temp(H,d,w,other+ice);f=micro.flux(T,Pa,d,w-other,ice,ne,r0,alpha)
    if rr>=Rmax and f>0:f=0.
    return [f/(3*coef*rr*rr)]
   def depleted(t,y):return float(y[0])-r0
   depleted.terminal=True;depleted.direction=-1
   if old==0 and rhs(0,[r0])[0]<=0:
    new=0.;event[j,k]=0.
   else:
    sol=solve_ivp(rhs,(0.,dt),[R],events=depleted,rtol=2e-8,atol=2e-13,method='RK45')
    if not sol.success:raise ArithmeticError('radius subflow integration')
    if len(sol.t_events[0]):new=0.;event[j,k]=float(sol.t_events[0][0])
    else:
     rr=float(sol.y[0,-1])
     if rr<r0-1e-13 or rr>Rmax+1e-13:raise ArithmeticError('radius flow finite bank')
     new=min(available,amount(max(r0,rr)))
   if event[j,k]>=0:rel[j,k]=ne;U[j]+=ne;N[j,k]=0.
   I[j,k]=new;dI[j,k]=new-old
  q[j,6]=w-I[j].sum()
 return q,I,N,U,dI,rel,event

def run(q,s,N0,U0,Ng0,z,xyz,rad,alpha,records,dt,variance,bins,method,mode,archive_heat=None):
 q=q.copy();s=s.copy();I,N=B.init(q,N0,variance,bins);U=U0.copy();Ng=np.zeros(I.shape[1]);totalN=N.sum()+U.sum()+Ng0;initial=Q.book(q,s,z,xyz,rad);t=0.;energy=0.;a={k:[] for k in ('q','s','I','N','U','Ng','hist','res','flow','events','heat','M','per','flux','forcing','preHeatQ','preHeatS','preHeatI','preHeatN','record')};reason=None;V=B.validate
 def snap():
  m=Q.geometry(q);Ts,Td,Lf=C.ground.surface_decode(s[None],p,C.CS,C.CD);book=Q.book(q,s,z,xyz,rad)-initial;book[2]-=energy
  for k,v in dict(q=q,s=s,I=I,N=N,U=U,Ng=Ng,hist=np.r_[t,*m['T'],*m['P'],Ts[0],Td[0],Lf[0],I.sum(axis=1),q[:,6],B.moments(I,N).ravel(),energy],res=np.r_[book,N.sum()+U.sum()+Ng.sum()+Ng0-totalN]).items():a[k].append(v.copy())
 def phase(q,I,N,U,h,rev):
  if method=='event':return phase_event(q,I,N,U,h,alpha,rev)
  b,i,n,u,d,r=B.phase(q,I,N,U,h,alpha,rev);return b,i,n,u,d,r,np.where(r>0,h,-1.)
 snap()
 for k,rec in enumerate(records):
  # Archived source is a controlled comparison only. Refreshed source is exact Q173
  # all-bin optical/heat evaluated on actual current state, using midpoint calendar;
  # one source update per 100s macro, distributed as constant tendency.
  if mode=='held':
   H=archive_heat['heat'][k];M=archive_heat['M'][k];per=archive_heat['per'][k];flux=archive_heat['flux'][k];fr=archive_heat['forcing'][k];pre=[archive_heat[x][k] for x in ('preHeatQ','preHeatS','preHeatI','preHeatN')]
  else:
   pre=[x.copy() for x in (q,s,I,N)];_,_,led=K.heat(q,s,I,N,xyz,rec,True);H=led['heat'];M=led['M'];per=led['per'];flux=led['flux'];fr=led['forcing']
  for name,v in zip(('preHeatQ','preHeatS','preHeatI','preHeatN'),pre):a[name].append(v)
  for name,v in dict(heat=H,M=M,per=per,flux=flux,forcing=fr,record=rec).items():a[name].append(v)
  elapsed=0.
  while elapsed<rec[0]-1e-9:
   ds=min(dt,rec[0]-elapsed);share=ds/rec[0]
   try:
    V(q,I,N);b,i,n,u,di,rel1,e1=phase(q,I,N,U,ds/2,False);b,c,i,n,ng,F,Fn,vel,Re=B.settle(b,s,i,n,Ng,xyz,rad,ds,True)
    # Exact same heat ledger as Q173 per macro; no source is invented.
    V(b,i,n);b[:,4]+=share*H[:2];c[1]+=share*H[2];c[2]+=share*H[3];V(b,i,n);C.ground.surface_decode(c[None],p,C.CS,C.CD)
    b,c,ex=K.ground_exchange(b,c,xyz,rad,ds);V(b,i,n);b,i,n,u,dj,rel2,e2=phase(b,i,n,u,ds/2,True);V(b,i,n)
   except (ValueError,ArithmeticError) as e:reason=str(e);break
   q,s,I,N,U,Ng=b,c,i,n,u,ng;t+=ds;elapsed+=ds;energy+=share*H[-2]
   a['flow'].append(np.r_[ds,di.ravel(),dj.ravel(),rel1.ravel(),rel2.ravel(),F.ravel(),Fn.ravel(),vel.ravel(),Re.ravel(),ex])
   a['events'].append(np.stack((e1,e2)));snap()
  if reason:break
 return {k:np.asarray(v) for k,v in a.items()},reason
