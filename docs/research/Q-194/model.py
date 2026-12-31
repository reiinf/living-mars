"""Continue exact Q188 terminal states with a once-initialized finite source.
Alternative shallow lateral contact is independent from original time zero."""
from pathlib import Path
import math,sys,importlib.util,json
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q=load('q194_q188','Q-188/model.py');q182=q.q;q164=q182.q164;p=q.p;g=q.g;sha=q.sha
RESULTS={r['label']:r for f in (D/'Q-188').glob('results-*.json')for r in json.load(open(f))['cases']}
def opening(label,shallow=False):
 old=RESULTS[label];file=D/'Q-188'/f'{label}.npz';a=np.load(file);assert sha(file)==old['archiveSHA']
 x,Q,S,TD,y=q182.opening(old['sourceArchive'],old['cell']);src=old['source'].copy()
 for k in ('cap','T'):src[k]=np.array(src[k],float)
 if shallow:
  # Counterfactual contact from time zero only. Source is a lateral separate
  # hot inert volume adjacent to first deep cell, not a replacement of soil
  # or relocation of already-evolved deep source. Same capacity and T0/J.
  T=a['T'].copy();start=float(x['tstart']);index=0
  for k,o in [('Q',Q),('S',S),('TD',TD),('y',y)]:assert np.array_equal(a[k],o)
 else:
  Q,S,TD,y,T=[a['steps_'+k][-1].copy()for k in ('Q','S','TD','y','T')];start=float(a['records'][-1,1]+.5*a['records'][-1,0]);index=len(x['Cdeep'])-1
 x['tstart']=start;src['index']=index;src['depthCenter']=float(np.sum(np.load(D/'Q-170'/f"{x['source']}.npz")['dz'][:index+1])+.5*np.load(D/'Q-170'/f"{x['source']}.npz")['dz'][index+1])
 # equal existing thermal node depth/capacity ensures same K geometry; this
 # is independent of observed hot source characteristics.
 if src['n']>0:
  oldDz=np.load(D/'Q-170'/f"{x['source']}.npz")['dz'][index+1]
  assert abs(src['bottomDz']-oldDz)<1e-14
 return x,Q,S,TD,y,T,src,dict(parent=label,parentSHA=sha(file),parentSeconds=0. if shallow else old['acceptedSeconds'],shallow=shallow)
def transfer(TD,S,T,src,x,dt):
 if src['index']==len(x['Cdeep'])-1:return q.transfer(TD,S,T,src,x,dt)
 # Exact original two-body network via permutation of actual equal-capacity
 # deep receiver index. Undo permutation before native TES thermal solve.
 k=src['index'];tmp=TD.copy();tmp[:,[k,-1]]=tmp[:,[-1,k]]
 u,s,t,F,err,pair=q.transfer(tmp,S,T,src,x,dt);u[:,[k,-1]]=u[:,[-1,k]]
 if not np.all(x['Cdeep']==x['Cdeep'][-1]):raise ValueError('only exact equal capacity layer permutation')
 s[:,2]=u@x['Cdeep']
 return u,s,t,F,err,pair
def step(Q,S,TD,y,T,src,x,rec,micro=60.):
 B=q.total(Q,S,y,T,src,x);td,s,Tn,F,err,pair=transfer(TD,S,T,src,x,rec[0])
 # Native Q182 actual operation (sealed to isolate heat, no unmeasured
 # vent). Full coupled Q164 solar/thermal/vertical/Q45 surface physics.
 Qn,Sn,TDn,yn,st=q182.step(Q,s,td,y,x,rec,'sealed',micro)
 after=q.total(Qn,Sn,yn,Tn,src,x);res=after-B;res[2]-=np.longdouble(st['toa'])
 if np.max(abs(res)/np.maximum(1.,abs(B)))>4e-11:raise ArithmeticError('finite source/column budget')
 return Qn,Sn,TDn,yn,Tn,dict(st,sourceFlux=F,sourcePairResidual=err,sourcePreTd=td,sourcePreS=s,resall=np.asarray(res,float))
def estimate(src):
 # Analytic homogeneous half-space *imposed* T step diagnostic, not source
 # forecast. Diffusivity k/Cv actual Q164 conditional material. 50% step
 # response at depth z using erfc inverse (time measured from step).
 from scipy.special import erfcinv
 cv=1.008e6;alpha=src['lambdaSoil']/cv if src['n'] else 0.
 z=src['depthCenter'];return dict(alpha=alpha,depth=z,t50_s=z*z/(4*alpha*erfcinv(.5)**2) if alpha else None,t10_s=z*z/(4*alpha*erfcinv(.1)**2)if alpha else None)
