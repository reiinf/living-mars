"""Fix Q146 trace-mantle completion without threshold release.
Actual Q157 variable-gas drag & shared transport; fail closed if q8 cannot
represent a surviving positive mantle. No integer rounding of continuum N.
"""
from pathlib import Path
import math,sys,importlib.util,numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
Q=load('q163_q157',D/'Q-157/model.py');L=Q.L;K=Q.K;B=Q.B;A=Q.A;p=Q.p;G=Q.G;RD=Q.RD;M=K.M
class RepresentationGuard(ValueError):
 def __init__(self,stage,i,j,I,N,W,expected=None):
  self.detail=dict(stage=stage,cell=int(i),layer=int(j),ice=float(I),active=float(N),water=float(W),expected=None if expected is None else float(expected));super().__init__(f'{stage}: cell={i}, layer={j}, ice={I:.17g}, N={N:.17g}, W={W:.17g}, expected={expected}')
def exact_support(q,N,stage):
 I=K.ice(q);n=N[:,:,2];bad=(I>0)!=(n>0)
 if np.any(bad):
  i,j=np.argwhere(bad)[0];raise RepresentationGuard(stage,i,j,I[i,j],n[i,j],q[i,j,5])
 if np.any(N<0) or not np.isfinite(N).all():raise ValueError('finite nonnegative continuum active count')
def release(q,N):
 # Physical transport is not phase change. A positive core count with no
 # represented ice is a representational failure, not automatic evaporation.
 exact_support(q,N,'transport support');return N.copy(),np.zeros_like(N[:,:,2])
def pack(N):
 # Fourth channel is a nonnegative numerical residue of the eligible count,
 # not another physical cohort; same donor transport as eligible count.
 if N.shape[-1]==3:return np.concatenate((N,np.zeros_like(N[:,:,:1])),axis=2)
 if N.shape[-1]!=4:raise ValueError('three count classes plus eligible compensation only')
 return N
def downsum(a,b):
 # Error-free TwoSum, then downward-round the leading value to keep the
 # residue nonnegative. No core is forced to integer or discarded at 1 ulp.
 a=float(a);b=float(b);s=a+b;v=s-a;e=(a-(s-v))+(b-v)
 if e<0:
  lower=np.nextafter(s,-np.inf);e+=s-lower;s=lower
 if s<0 or e<0:raise ArithmeticError('nonnegative count expansion')
 return s,e
def micro(q,C,z,N,dt,Rs,Cps,alpha=1.,gate='AIDA'):
 if not 0<=alpha<=1 or gate not in ('AIDA','high'):raise ValueError('kinetic controls')
 exact_support(q,N,'micro opening')
 q=q.copy();N=pack(N).copy();_,a=K.geom(q,C,z,Rs,Cps);Pbase=np.column_stack((a['Pb'],a['Pi']));events=[];ledger=[];I0=K.ice(q)
 for j,k in np.argwhere((q[:,:,5]>0)|(N[:,:,2]>0)):
  row=q[j,k];w=row[5];i=I0[j,k];R=a['r'][j,k];cp=a['cp'][j,k];H=a['H'][j,k];T=a['T'][j,k];Pa=Pbase[j,k];S=K.saturation(T,Pa,R,w-i)
  if T>K.th.TM:
   if i>0 or N[j,k,2]>0:raise ValueError('melting outside kinetic domain')
   continue
  crit=M.critical(T,gate);oldN=N[j,k,2];active=oldN;new=False;free0=float(N[j,k,0]);low0=float(N[j,k,3]);lowleft=low0
  if oldN==0 and (free0>0 or low0>0) and crit is not None and S>=crit and S>M.pressure_eq(T,RD)/M.psat(T) and alpha>0:active,lowleft=downsum(free0,low0);new=True
  if active<=0:continue
  def rhs(x):
   t=float(K.temp(H,cp,w,x));r=M.radius(x,active,RD);delta=Pa*p.Rv*(w-x)/(R+p.Rv*(w-x))-M.pressure_eq(t,r);D0=M.D0*(t/273.15)**1.5*M.PREF/Pa
   return active*delta/(math.sqrt(2*math.pi*p.Rv*t)/(4*math.pi*r*r*alpha)+p.Rv*t/(4*math.pi*r*D0)) if alpha else 0.
  f=rhs(i);end=i;complete=False;res0=0.;bound=i
  if f>0 and i<w:
   pp=B.local_params(row,a['d'][j,k],R,cp,Pa/G);eq,_=K.th.equilibrium(row[None],pp);bound=max(i,w-eq[0,6]);span=bound-i
   # Dimensionless root even when mantle mass << former absolute 1e-16.
   if span>0:end=i+span*brentq(lambda y:y-dt*rhs(i+span*y)/span,0.,1.,xtol=5e-15)
  elif f<0 and i>0:
   # Exact finite depletion check: zero mantle only if backward Euler
   # balance permits reaching zero with actual flux. Release no count before.
   res0=-i-dt*rhs(0.)
   if res0>=0:end=0.;complete=True
   else:end=i*brentq(lambda y:y-1-dt*rhs(i*y)/i,0.,1.,xtol=5e-15)
  # If an attempted newly activated mantle cannot grow, keep eligible cores
  # free; never create a zero-mantle active population.
  if new and end==0:continue
  if not 0<=end<=w:raise ArithmeticError('finite mantle stock')
  q[j,k,6]=w-end;represented=w-q[j,k,6]
  if end>0 and represented<=0:raise RepresentationGuard('micro positive mantle below q8 resolution',j,k,represented,active,w,end)
  if new:N[j,k,0]=0.;N[j,k,3]=lowleft;N[j,k,2]=active
  if complete:
   high,low=downsum(free0,active);N[j,k,0]=high;N[j,k,3]=math.fsum((low0,low));N[j,k,2]=0.
  # Exact signed residual of the split two-component number expression.
  # The only possible remainder is floating arithmetic at the low channel,
  # not the formerly lost full active count. Explicitly record and guard.
  nerr=math.fsum((float(N[j,k,0]),float(N[j,k,3]),float(N[j,k,2]),-free0,-low0,-float(oldN)))
  bound=2*np.spacing(max(low0,float(N[j,k,3])))+np.nextafter(0.,1.)
  if abs(nerr)>bound:raise ArithmeticError('eligible compensation residual exceeded low-channel ulp')
  if end!=i or new:events.append([j,k,T,S,crit or -1,i,end,active,M.radius(end,active,RD),f])
  if end!=i or new or complete:ledger.append([j,k,i,end,represented,oldN,N[j,k,2],float(complete),float(new),f,res0,w,H,cp,R,Pa,free0,low0,N[j,k,0],N[j,k,3],nerr,bound])
 exact_support(q,N,'micro closing')
 # Extended ledger returned separately by caller; no mutation of prior model.
 return q,N,np.asarray(events).reshape(-1,10),np.asarray(ledger).reshape(-1,22)
def step(q,C,s,N,Ng,z,m,rec,opts,mode='finiteRe'):
 # use Q151/Q157 actual transaction with private replacement of only the
 # phase source and support-release callbacks. Capture audit ledger locally.
 auditpack=[];N=pack(N)
 def mic(*args,**kw):
  q,N,ev,ledger=micro(*args,**kw);auditpack.append(ledger);return q,N,ev
 # Local proxy overrides K.micro/checkn while preserving all other actual
 # variable geometry, optical and ground operators.
 import types
 proxy=types.SimpleNamespace(**dict(vars(K),micro=mic))
 fn=K.clone(L.step,K=proxy,release=release,radii=Q.radii if mode=='finiteRe' else L.radii)
 q,C,s,N,Ng,led=fn(q,C,s,N,Ng,z,m,rec,opts,'dynamic' if mode=='finiteRe' else 'fixed')
 led['mantleLedger']=auditpack[0]
 # Verify positive represented support at each *physical* operator and audit
 # independent ice extensive packets, before allowing a state to commit.
 qs=led['qs'];I=[K.ice(x) for x in qs];fr=led['frozen'];If=K.ice(fr);f=led['mix'][:,None]/qs[0,:,:,0];mix=I[0].copy();d=I[0][:,0]*f[:,0]-I[0][:,1]*f[:,1];mix[:,0]-=d;mix[:,1]+=d
 fall=I[1].copy();fall[:,0]+=led['fall'];fall[:,1]-=led['fall'];ground=I[3].copy();ground[:,0]-=led['settle'];net=np.zeros_like(I[4]);ff=led['FX'][:,:,7];np.add.at(net,m.l,-ff);np.add.at(net,m.r,ff);adv=I[4]+rec[0]*net/m.area[:,None]
 expected=np.stack([mix,fall,I[2],ground,adv]);represented=np.stack([I[1],I[2],I[3],I[4],If]);Ws=np.stack([qs[1,:,:,5],qs[2,:,:,5],qs[3,:,:,5],qs[4,:,:,5],fr[:,:,5]])
 # Subtracting W-V may change last bits: permit only scaled floating
 # arithmetic error, not loss of positive support or artificial release.
 error=abs(represented-expected);tol=64*np.finfo(float).eps*np.maximum(Ws,abs(expected))+np.nextafter(0.,1.)
 bad=(error>tol)|((expected>0)!=(represented>0))
 if np.any(bad):
  stage,i,j=np.argwhere(bad)[0];raise RepresentationGuard('independent ice packet support '+str(stage),i,j,represented[stage,i,j],led['Nstates'][stage+1,i,j,2],Ws[stage,i,j],expected[stage,i,j])
 led.update(iceExpected=expected,iceRepresented=represented,icePacketError=error,icePacketTolerance=tol)
 return q,C,s,N,Ng,led
