"""Finite conditional dry-substrate continuation, never changes Q45 surface/air bounds."""
from pathlib import Path
import numpy as np, json, inspect, importlib.util,sys
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q202_q194',D/'Q-194/model.py');q194=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q194;spec.loader.exec_module(q194)
q=q194.q;q182=q194.q182;q164=q194.q164;p=q194.p;g=q194.g;sha=q194.sha
RESULTS={r['label']:r for f in (D/'Q-194').glob('results-*.json')for r in json.load(open(f))['cases']}
SOL=88775.;HI=350.;T0=310.
# NIST SRD69 CAS10034-94-3, Mg2SiO4 solid Shomate coefficients.
A,B,C,D4,E=140.8749,47.15201,-12.22770,1.721771,-3.147210
def cp(T):
 t=np.asarray(T)/1000.;return A+B*t+C*t*t+D4*t*t*t+E/(t*t)
def intcp(T):
 t=np.asarray(T)/1000.;return 1000*(A*t+B*t*t/2+C*t*t*t/3+D4*t**4/4-E/t)
def h(T,mode):
 T=np.asarray(T);return T if mode=='constant' else np.where(T<=T0,T,T0+(intcp(np.maximum(T,T0))-intcp(T0))/cp(T0))
def secs(old,new,mode):
 d=new-old
 return np.divide(h(new,mode)-h(old,mode),d,out=np.where(new<=T0,1.,cp(new)/cp(T0)) if mode!='constant' else np.ones_like(new),where=abs(d)>1e-8)
def factor(T,mode):
 # Conditional nonnegative split: contact+gas fixed, or entire inherited
 # k assigned to radiative term at 310K. Not a field-bound on total k.
 return np.ones_like(T) if mode!='rad' else (np.maximum(T,T0)/T0)**3
def drycheck(t):
 if np.any((t<g.Tlo)|(t>HI)):raise ValueError(f'dry analogue outside [{g.Tlo},{HI}] K; trial={float(np.max(t)):.8f}K')
def opening(label):
 old=RESULTS[label];file=D/'Q-194'/f'{label}.npz';a=np.load(file);assert sha(file)==old['archiveSHA']
 x,*_,src,meta=q194.opening(old['parent'],False)
 # matched exact high checkpoint for none. Q194 histories share same forcing.
 j=np.where(a['history'][:,0]==RESULTS['high']['acceptedSeconds'])[0][0]
 Q,S,TD,y,T=[a['steps_'+k][j].copy() for k in ('Q','S','TD','y','T')];x['tstart']=float(a['records'][j,1]+a['records'][j,0]/2)
 assert np.array_equal(TD@x['Cdeep'],S[:,2])
 return x,Q,S,TD,y,T,src,dict(parent=label,parentSHA=sha(file),checkpointIndex=int(j),parentSeconds=float(a['history'][j,0]),epoch=x['tstart'])
def linpair(c,old,K,dt):
 M=np.diag(c/dt)
 for j,k in enumerate(K):
  M[j,j]+=k;M[j+1,j+1]+=k;M[j,j+1]-=k;M[j+1,j]-=k
 return np.linalg.solve(M,c/dt*old)
def transfer(TD,S,T,src,x,dt,mode):
 drycheck(TD)
 if src['n']==0 or src['connect']==0:return q.transfer(TD,S,T,src,x,dt)
 c=np.r_[x['Cdeep'][-1],src['cap']];old=np.r_[TD[0,-1],T];K=np.r_[src['connect'],np.full(src['n']-1,src['internal'])]
 t=linpair(c,old,K,dt)
 if old[0]<=T0 and t[0]<=T0:return q.transfer(TD,S,T,src,x,dt)
 for i in range(60):
  cnew=c.copy();cnew[0]*=secs(old[:1],t[:1],mode)[0]
  K[0]=src['fraction']/(.5*src['bottomDz']/(src['lambdaSoil']*factor(t[:1],mode)[0])+.5*(src['depth']/src['n'])/src['k'])
  tn=linpair(cnew,old,K,dt)
  if max(abs(tn-t))<1e-11:break
  t=tn
 else:raise ArithmeticError('source nonlinear convergence')
 drycheck(tn[:1])
 if np.min(tn)<np.min(old)-1e-9 or np.max(tn)>np.max(old)+1e-9 or np.min(tn[1:])<=0:raise ArithmeticError('finite heat maximum principle')
 F=dt*K*(tn[1:]-tn[:-1]);delta=c*(tn-old);delta[0]=c[0]*(h(tn[0],mode)-h(old[0],mode))
 err=delta-np.r_[F[0],F[1:]-F[:-1],-F[-1]]
 if np.max(abs(err))>2e-6 or abs(delta.sum())>2e-6:raise ArithmeticError(('source nonlinear ledger',err))
 td=TD.copy();s=S.copy();td[0,-1]=tn[0];s[:,2]=h(td,mode)@x['Cdeep']
 return td,s,tn[1:],F,float(np.max(abs(err))),float(delta.sum())
def affine(H,W,td,C,K,dt):
 # Q164 exact original phase root and linear interior; use effective
 # secant heat capacity during Picard iteration. No hot surface path.
 nd=len(C);M=np.diag(C/dt)
 for j in range(nd):
  M[j,j]+=K[j]
  if j>0:M[j,j-1]-=K[j]
  if j<nd-1:M[j,j]+=K[j+1];M[j,j+1]-=K[j+1]
 rhs=C*td/dt;v=np.zeros(nd);v[0]=K[0];a=np.linalg.solve(M,rhs);b=np.linalg.solve(M,v)
 def f(t,kind):return q164.CS*t+W*g.hs(t,kind,p)+dt*K[0]*((1-b[0])*t-a[0])
 hmi=f(g.Tm,'ice');hml=f(g.Tm,'liquid')
 if H<hmi:
  if H<f(g.Tlo,'ice'):raise ValueError('TES surface below Q45 phase domain')
  t=brentq(lambda T:f(T,'ice')-H,g.Tlo,g.Tm,xtol=1e-10)
 elif H>hml:
  if H>f(g.Thi,'liquid'):raise ValueError('TES surface above Q45 phase domain')
  t=brentq(lambda T:f(T,'liquid')-H,g.Tm,g.Thi,xtol=1e-10)
 else:t=g.Tm
 return a+b*t,t
def diffuse(H,W,td,C,K,dt,mode):
 drycheck(td)
 guess,ts=affine(H,W,td,C,K,dt)
 if np.max(td)<=T0 and np.max(guess)<=T0:return q164.diffuse(H,W,td,C,K,dt)
 for i in range(60):
  ce=C*secs(td,guess,mode)
  kf=factor(np.r_[ts,guess],mode);ks=K*2/(1/kf[:-1]+1/kf[1:])
  tn,ts=affine(H,W,td,ce,ks,dt)
  if max(abs(tn-guess))<1e-11:break
  guess=tn
 else:raise ArithmeticError('dry diffusion nonlinear convergence')
 drycheck(tn);flux=dt*ks*(np.r_[ts,tn[:-1]]-tn);Hn=H-flux[0];delta=C*(h(tn,mode)-h(td,mode));res=(Hn-H)+delta.sum()
 if abs(res)>2e-5 or np.max(abs(delta-(flux-np.r_[flux[1:],0.])))>2e-5:raise ArithmeticError(('dry nonlinear ledger',res))
 return Hn,tn,flux,ts,res
def groundstep(mode):
 # Retain exact native Q164 vertical/radiation/Q45 ordering and surface
 # guards. Replace ONLY private dry diffusion & solid enthalpy encoding.
 s=inspect.getsource(q164.step);assert s.count('sn[:,2]=tdn@C')==1 and s.count('def step(')==1
 s=s.replace('sn[:,2]=tdn@C','sn[:,2]=_dry_h(tdn)@C').replace('def step(','def hotstep(')
 ns=dict(q164.__dict__);ns.update(diffuse=lambda H,W,td,C,K,dt:diffuse(H,W,td,C,K,dt,mode),_dry_h=lambda T:h(T,mode))
 exec(compile(s,'<Q164 dry enthalpy-only branch>','exec'),ns);return ns['hotstep']
def step(Q,S,TD,y,T,src,x,rec,mode,micro=60.):
 B=q.total(Q,S,y,T,src,x);td,s,Tn,F,err,pair=transfer(TD,S,T,src,x,rec[0],mode)
 # Native Q182 with a narrowly scoped local dry solver. Q45 surface and
 # equivalent bulk-energy guard remain active; no Cp change to pore/air.
 old=q164.step;q164.step=groundstep(mode)
 try:Qn,Sn,TDn,yn,st=q182.step(Q,s,td,y,x,rec,'sealed',micro)
 finally:q164.step=old
 res=q.total(Qn,Sn,yn,Tn,src,x)-B;res[2]-=np.longdouble(st['toa'])
 if np.max(abs(res)/np.maximum(1.,abs(B)))>4e-11:raise ArithmeticError('coupled finite energy')
 return Qn,Sn,TDn,yn,Tn,dict(st,sourceFlux=F,sourcePairResidual=err,sourcePreTd=td,sourcePreS=s,resall=np.asarray(res,float))
