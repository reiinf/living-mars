"""One initial finite sensible-heat source under the exact Q182 local column.
CFmu analog thickness, not actual Cerberus geography or IX hit energy."""
from pathlib import Path
import math,sys,importlib.util,json,hashlib
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q=load('q188_q182','Q-182/model.py');p=q.p;g=q.ground;sha=q.sha
CF_AREA=221e6;VLO=1.1e7;VHI=2.8e7
def source(x,mode,vol,rho,cp,dT,fraction,k,n,connected=True):
 if mode=='none':return dict(mode=mode,cap=np.zeros(0),T=np.zeros(0),connect=0.,internal=0.,area=0.,depth=0.,volume=0.,rho=0.,cp=0.,dT=0.,k=0.,fraction=0.,n=0,connected=False,Tref=0.,sourceExcessJ=0.,sourceAbsoluteJ=0.,analogueExcessJ=0.,sourceMassKg=0.,lambdaSoil=0.,bottomDz=0.)
 if not VLO<=vol<=VHI or not 1000<=rho<=3000 or not 630<=cp<=1200 or not 0<=dT<=1000 or not 0<fraction<=1 or not .037<=k<=.041 or type(n)is not int or n<1:raise ValueError('outside declared conditional analogue controls')
 a=np.load(D/'Q-170'/f"{x['source']}.npz");j=x['cell'];A=float(x['m'].area[0]);f=fraction;th=vol/CF_AREA;dz=th/n;lam=float(a['lambda_'][j]);bd=float(a['dz'][-1]);Tref=float(x['originTd'][0,-1])
 if A*f>CF_AREA or lam<=0 or bd<=0 or not 155<=Tref<=310:raise ValueError('geometry and thermal source overlap unsupported')
 # Explicit small-area subgrid conductive patch, homogenized at the
 # receiving soil-cell scale; source area is not full CFmu.
 cap=np.full(n,f*dz*rho*cp);T=np.full(n,Tref+dT);contact=f/(.5*bd/lam+.5*dz/k) if connected else 0.;inside=f*k/dz
 return dict(mode=mode,cap=cap,T=T,connect=contact,internal=inside,area=f*A,depth=th,volume=f*A*th,rho=rho,cp=cp,dT=dT,k=k,fraction=f,n=n,connected=connected,Tref=Tref,sourceExcessJ=float(A*cap.sum()*dT),sourceAbsoluteJ=float(A*(T@cap)),analogueExcessJ=vol*rho*cp*dT,sourceMassKg=f*A*th*rho,lambdaSoil=lam,bottomDz=bd,analogueVolume=vol)
def transfer(TD,S,T,src,x,dt):
 # Backward Euler solve of bottom receiver and n finite slab source
 # nodes, insulated outer boundary; shared face flux exactly once.
 if src['n']==0 or src['connect']==0.:return TD.copy(),S.copy(),T.copy(),np.zeros(src['n']),0.,0.
 c=np.r_[x['Cdeep'][-1],src['cap']];old=np.r_[TD[0,-1],T];K=np.r_[src['connect'],np.full(src['n']-1,src['internal'])]
 M=np.diag(c/dt)
 for j,k in enumerate(K):
  M[j,j]+=k;M[j+1,j+1]+=k;M[j,j+1]-=k;M[j+1,j]-=k
 tn=np.linalg.solve(M,c/dt*old);F=dt*K*(tn[1:]-tn[:-1]);change=c*(tn-old)
 err=change-np.r_[F[0],F[1:]-F[:-1],-F[-1]]
 if src['n']==1:err=change-np.r_[F[0],-F[0]]
 if np.max(abs(err))>1e-6 or abs(change.sum())>1e-6:raise ArithmeticError('finite source/soil face ledger')
 if min(tn)<min(old)-1e-9 or max(tn)>max(old)+1e-9:raise ArithmeticError('conductive maximum principle')
 if not g.Tlo<=tn[0]<=g.Thi:raise ValueError('source would exceed Q45 soil temperature domain; no unsupported high-temperature path')
 # All source nodes temperature >0, finite inert solid sensible capacity
 # only. Source-side material parameters explicitly unvalidated at high T.
 if min(tn[1:])<=0:raise ValueError('source thermal domain')
 td=TD.copy();s=S.copy();td[0,-1]=tn[0];s[:,2]=td@x['Cdeep']
 return td,s,tn[1:],F,float(np.max(abs(err))),float(change.sum())
def total(Q,S,y,T,src,x):
 B=q.book(Q,S,y,x).copy();B[2]+=np.sum(src['cap'].astype(np.longdouble)*T.astype(np.longdouble),dtype=np.longdouble);return B
def step(Q,S,TD,y,T,src,x,rec,law,micro=10.):
 prev=total(Q,S,y,T,src,x);td,s,Tn,F,err,pair=transfer(TD,S,T,src,x,rec[0])
 # Actual native Q182 state evolution, same finite pore stock, moving local
 # two-layer vertical/ground transport, spectral/solar clock, TES multilayer.
 Qn,Sn,TDn,yn,st=q.step(Q,s,td,y,x,rec,law,micro)
 now=total(Qn,Sn,yn,Tn,src,x);res=now-prev;res[2]-=np.longdouble(st['toa'])
 if np.max(abs(res)/np.maximum(1.,abs(prev)))>4e-11:raise ArithmeticError(('source+actual column/pore budget',res))
 return Qn,Sn,TDn,yn,Tn,dict(st,sourceFlux=F,sourcePairResidual=err,sourcePairEnergy=pair,sourceBefore=T.copy(),sourceAfter=Tn,sourcePreS=s,sourcePreTd=td,resall=np.asarray(res,float))
