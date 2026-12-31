"""Inverse initial finite heat/contact budgets, no new trajectories or IX."""
from pathlib import Path
import math,json,hashlib,sys,importlib.util
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,rel):
 s=importlib.util.spec_from_file_location(name,D/rel);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
m=load('q248_q230','Q-230/model.py');q=m.q;c=m.c
g=load('q248_q231','Q-231/model.py')
TREF=188.39045262750687;SOL=88775.
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def stockfile(rel,final):
 p=D/rel;z=np.load(p)
 if final=='steps':a={k:z['steps_'+k][-1]for k in ('Q','S','TD','y','T')}
 elif final=='last':a={k:z[k][-1]for k in ('Q','S','TD','y','T')}
 else:a={k:z[k]for k in ('Q','S','TD','y','T')}
 a['Cdeep']=z['Cdeep'] if 'Cdeep'in z else np.load(D/'Q-188/large_hot.npz')['Cdeep'];a['archive']=rel;a['sha']=sha(p);return a
def escrow(a):
 # Exact same finite receiver construction as Q231, on actual Q214 finals.
 x,*_=g.old.opening('fast_day',0);Q,T,Pr,pv=g.old.air(a['Q'].copy(),x)
 S=a['S'];F=float(S[0,0]);Ts,_,L=g.old.ground.surface_decode(S,g.old.p,g.CS,g.old.CD);Ts=float(Ts[0]);L=float(L[0]);I=F-L
 Va=.1;d=(Pr-pv)*Va/(g.R*T);v=pv*Va/(g.RV*T);row=Q[0,0]
 if d>=row[0]-row[5] or v>=row[6]:raise ValueError('finite donor')
 U=d*(g.CP-g.R)*T+v*(g.old.hv(T)-g.RV*T)+float(S[0,1])-q.PR*(I*q.VI+L*q.VL)
 return dict(d=float(d),w=float(F+v),U=float(U),V=float(Va+I*q.VI+L*q.VL),C=g.CS,Tsurface=Ts,gasT=float(T),surfaceI=I,surfaceL=L)
def cases():
 j=json.load(open(D/'Q-231/results.json'));src=json.load(open(D/'Q-208/results-mineral.json'))['source'];C=src['cap']
 rows=[]
 for name,rel,how,key,index in [('genesis','Q-188/large_hot.npz','initial','q214-opening',None),('shallow-final','Q-214/shallow-03.npz','last',None,0),('middle-final','Q-214/middle-03.npz','last',None,2),('deep-final','Q-208/mineral.npz','steps','q208-mineral',4),('no-source-final','Q-208/none.npz','steps','q208-none',4)]:
  a=stockfile(rel,how);d,w,U=map(float,a['y']);pore=dict(d=d,w=w,U=U,V=j['banks']['q214-opening']['x']['V'])
  b=escrow(a)
  if key:
   bb=j['banks'][key]['b'];assert max(abs(b[k]-bb[k])for k in bb)<1e-8
  rows.append(dict(name=name,pore=pore,receiver=b,sourceC=C if len(a['T']) else [],sourceT=a['T'].tolist(),soilT=a['TD'].ravel().tolist(),soilC=a['Cdeep'].tolist(),location=index,archive=rel,sha=a['sha']))
 return rows
def targets(a):
 d,w,V=[a[k]for k in ('d','w','V')];out=[]
 for tag in [0.,.1,.89]:
  for label,F,t in [('onset',0.,None),('one-percent',.01,None),('full',1.,None),('warm280',1.,280.)]:
   if tag==.89 and t is None:
    if label!='full':continue # no unsupported mixed states returned
    # stable strict all-liquid state at HD lower endpoint, no onset assertion.
    t=m.TMIN;label='supported-liquid-at-273.15'
   if tag==0:
    z=q.melt(d,w,V,F)if t is None else q.at_equil(t,d,w,V)
    dec=q.decode([d,w,z['U']],V)
   else:
    z=m.coexist(d,w,V,tag,F)if t is None else (m.at(t,d,w,V,tag,1.) if t<=m.TM else c.warm(t,d,w,V,tag,'HD'))
    dec=m.decode([d,w,z['U']],V,tag)
   if abs(dec['T']-z['T'])>1e-7 or abs(dec['l']-z['l'])>1e-7:raise ArithmeticError('strict inverse')
   out.append(dict(tag=tag,label=label,T=z['T'],U=z['U'],S=z['S'],l=z['l'],i=z['i'],v=z['v'],P=z['P'],physicalScope='strict conditional Q218/Q230 phase only'))
 # Necessary cold stability bound for α=.89, no actual melt state or unsupported K:
 t=brentq(lambda T:q.phase_delta(T,q.at(T,d,w,V,0.)['P'])-m.RU*T*m.TRACE,273.,m.TMIN,xtol=1e-12)
 z=q.at(t,d,w,V,0.)
 out.append(dict(tag=.89,label='necessary-cold-bound-not-onset',T=t,U=z['U'],S=z['S'],l=0.,i=z['i'],v=z['v'],P=z['P'],physicalScope='all admitted trace liquids stable against melting below this T; strict melt unsupported'))
 return out
def receiver_delta(T,b):
 z=q.at_equil(T,b['d'],b['w'],b['V'])
 return z['U']+b['C']*T-b['U']
def weights(f,n,policy):
 if policy=='uniform':return np.full(n,f)
 if policy=='front':return np.clip(n*f-np.arange(n),0,1)
 if policy=='back':return np.clip(n*f-np.arange(n)[::-1],0,1)
 raise ValueError(policy)
def access(f,C,Ts,T,policy):
 return float(weights(f,len(C),policy)@(C*(Ts-T)))
def min_access(C,Ts,T,need,policy):
 if need<=0:return 0.
 if not len(C):return None
 cuts=[0.,1.] if policy=='uniform' else np.linspace(0,1,len(C)+1)
 for lo,hi in zip(cuts[:-1],cuts[1:]):
  y0,y1=access(lo,C,Ts,T,policy),access(hi,C,Ts,T,policy)
  if y0>=need:return float(lo)
  if y1>=need and y1>y0:return float(lo+(hi-lo)*(need-y0)/(y1-y0))
 return None
def threshold(s,target,nsoil,r,f,policy):
 T=target['T'];C=np.array(s['sourceC']);Ts=np.array(s['sourceT'])
 A=target['U']-s['pore']['U'];B=receiver_delta(T,s['receiver'])
 # dry receiver law Q202 is exactly h(T)=T below 310K; all selected stock and targets below.
 soilT=np.array(s['soilT'])[:nsoil];soilC=np.array(s['soilC'])[:nsoil]
 if max([T,*soilT])>310:raise ValueError('dry sensible law')
 G=float(soilC@(T-soilT));need=A+r*B+G
 avail=access(f,C,Ts,T,policy);cap=float(weights(f,len(C),policy)@C)
 minimum=min_access(C,Ts,T,need,policy)
 # min uniform initial source temperature at same chosen C, not a recommended new initial condition.
 reqT=T+need/cap if cap else None
 fullC=float(sum(C));reqBudget=(T-TREF)*fullC+need/f if cap and policy=='uniform' else None
 # exact common-T max receiving fraction with fixed source and included soil.
 rcrit=(avail-A-G)/B if B>0 else None
 return dict(T=T,A=A,B=B,G=G,need=need,available=avail,margin=avail-need,capacity=cap,minAccess=minimum,
  minUniformSourceT=reqT,minUniformInitialSourceExcess=reqBudget,maxReceiverFraction=rcrit,
  maxReceiverC=(rcrit*s['receiver']['C'] if rcrit is not None else None),f=f,r=r,nsoil=nsoil,policy=policy)
