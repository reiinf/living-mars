"""Matched variable-species timestep and finite mantle event sensitivity.
Q181 exact physical operators, optional Q185-style sublimation subflow.
"""
from pathlib import Path
import math,sys,importlib.util,types,inspect,numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
S=load('q187_q181',D/'Q-181/model.py');X=S.X;O=S.O;F=S.F;Q=S.Q;K=S.K;B=S.B;A=S.A;p=S.p;G=S.G;RD=S.RD
def sublimation_event(i,N,dt,rhs):
 # Q185 radius ODE, but use stable mantle thickness instead of r-r_core.
 # For sub-ulp mantle I, direct r-r0 can round zero despite positive ice.
 coef=4*np.pi/3*917*N;r=K.M.radius(i,N,RD);x0=i/(coef*(r*r+r*RD+RD*RD)); 
 if not np.isfinite(x0) or x0<=0:raise ValueError('positive mantle thickness representation')
 def amount(y):
  x=x0*float(y);r=RD+x;return coef*x*(r*r+r*RD+RD*RD)
 def fun(t,y):
  # Only the RK trial extension is bounded; accepted state checked strictly.
  v=min(1.,max(0.,float(y[0])));rr=RD+x0*v;return [rhs(amount(v))/(3*coef*rr*rr*x0)]
 def exhausted(t,y):return float(y[0])
 exhausted.terminal=True;exhausted.direction=-1
 sol=solve_ivp(fun,(0.,dt),[1.],events=exhausted,rtol=2e-8,atol=2e-10,method='RK45')
 if not sol.success:raise ArithmeticError('Q185 normalized thickness integration')
 if len(sol.t_events[0]):return 0.,float(sol.t_events[0][0]),x0,int(sol.nfev)
 y=float(sol.y[0,-1])
 if not 0<y<=1.:raise ValueError('Q185 finite mantle endpoint outside physical support')
 return amount(y),-1.,x0,int(sol.nfev)
def micro_event(q,C,V,vl,I,N,z,dt,Rs,cp,alpha=1.):
 # Exact Q175 explicit split microphysical source except existing-mantle
 # negative-flux subflow: integrate event lifetime rather than one BE root.
 src=inspect.getsource(X.micro);old="""  if f<0 and i>0:
   res0=-i-dt*rhs(0.)
   if res0>=0:end=0.;complete=True
   else:end=i*brentq(lambda y:y-1-dt*rhs(i*y)/i,0.,1.,xtol=5e-15)"""
 new="""  eventTime=-1.;thick=0.;nfev=0.
  if f<0 and i>0:
   res0=-i-dt*rhs(0.);end,eventTime,thick,nfev=event_solver(i,active,dt,rhs);complete=eventTime>=0"""
 assert src.count(old)==1;src=src.replace(old,new)
 src=src.replace('f,res0,H,err,nerr])','f,res0,H,err,nerr,eventTime,thick,nfev])').replace('reshape(-1,17)','reshape(-1,20)')
 ns=dict(X.micro.__globals__,event_solver=sublimation_event);exec(compile(src,'<Q187 explicit Q185 sublimation event>','exec'),ns)
 return ns['micro'](q,C,V,vl,I,N,z,dt,Rs,cp,alpha)
def step(*args,method='BE',**kwargs):
 if method not in ('BE','event'):raise ValueError('explicit micro method')
 fn=K.clone(X.step,radius=S.radius,heat=S.heat,micro=micro_event if method=='event' else X.micro)
 return fn(*args,**kwargs)
