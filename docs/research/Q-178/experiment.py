from pathlib import Path
import sys,time,json,math,threading,hashlib,psutil,gc,statistics
import numpy as np
import accelerator as A
from scan import K,preheat
P=A.P;D=A.D;X=A.X;C=K.C;E=A.E
KEYS=('q','s','I','N','U','Ng');G=K.multicol.__globals__;old=G['properties'];base=K.optical_column;sha=A.old.sha
def bits(a,b):return X.bits(np.asarray(a),np.asarray(b))
def flatten(out):return dict(zip(KEYS,out[:6]))|out[6]|dict(frozen=out[7])
def direct(T,r,source='compiled'):
 return X.batch_original(T,r,source) if r<=100 else K.L.properties(T,r,source)
class Scope:
 def __init__(self,mode):self.mode=mode;self.policy=A.Policy();self.tls=threading.local();self.records={};self.lock=threading.Lock()
 def __enter__(self):
  assert K.optical_column is base and G['properties']is old;X.reset();K.L.properties.cache_clear();K.O.lib();K.O.q125();X.fixed();K.optical_column=self.col;G['properties']=self.prop;return self
 def __exit__(self,*exc):
  K.optical_column=base;G['properties']=old
 def col(self,Ts,T,q,I,N,S,mu,alb):
  loc=self.tls;loc.items=[]
  for j,k in np.argwhere(I>0):
   r=float(K.radius(I[j,k],N[j,k])*1e6);loc.items.append((float(T[j]),r,float(N[j,k]*math.pi*(r*1e-6)**2),int(j),int(k)))
  loc.pos=0;loc.remaining=A.BUDGET;loc.rows=[]
  key=hashlib.sha256(q.tobytes()+I.tobytes()+N.tobytes()).hexdigest()
  y=base(Ts,T,q,I,N,S,mu,alb);assert loc.pos==len(loc.items)
  with self.lock:
   assert key not in self.records;self.records[key]=(loc.rows,np.asarray(y[0]),np.asarray(y[1]['sw'][:,0]),loc.remaining)
  return y
 def prop(self,T,r,source):
  loc=self.tls;t,rr,area,j,k=loc.items[loc.pos];assert (T,r)==(t,rr);loc.pos+=1
  M,kind,cost=(None,'exact',0.)if self.mode=='exact'else self.policy.lookup(T,r,area,loc.remaining,self.mode)
  if M is None:
   sw,b,tail=direct(T,r,source);M=np.vstack((sw,b,tail))
  else:
   sw,b,tail=M[0],M[1:-1],M[-1];loc.remaining-=cost
  loc.rows.append((T,r,area,j,k,kind,cost,M.copy()))
  return sw,b,tail
def run(name,mode):
 path=D/'Q-168'/(name+'-first.npz');cfg=json.loads((path.parent/(name+'.json')).read_text());meta=next(m for m in cfg['archives']if m['name']==path.name);assert sha(path)==meta['sha256']
 a=dict(np.load(path));m,z,*_=C.q101.inputs();gc.collect();proc=psutil.Process();rss=[proc.memory_info().rss];stop=threading.Event()
 def sample():
  while not stop.wait(.025):rss.append(proc.memory_info().rss)
 th=threading.Thread(target=sample);th.start();ct=time.process_time();wt=time.perf_counter()
 try:
  with Scope(mode) as s:out=K.run_step(*(a[k+'0']for k in KEYS),z,m,a['record'],C.OMEGA,var=cfg['var'],bins=cfg['bins'],alpha=cfg['alpha'],broad=True,reverse=bool(cfg['offset']%2))
 finally:
  timing=dict(cpu=time.process_time()-ct,wall=time.perf_counter()-wt);stop.set();th.join();rss.append(proc.memory_info().rss);timing.update(rssPeak=max(rss),rssStart=rss[0])
 f=flatten(out);diff={};missing={}
 for k,v in f.items():
  if k not in a:
   x=meta['omitted'][k];h=hashlib.sha256(np.asarray(v,dtype='<f8').tobytes()).hexdigest();missing[k]=h==x['sha256'];continue
  x=a[k];d=float(np.max(abs(v-x),initial=0));diff[k]=dict(abs=d,rel=d/max(1e-30,float(np.max(abs(x),initial=0))),bits=bits(np.asarray(v,dtype='<f8'),x))
 if mode=='exact':assert all(d['bits']for d in diff.values())and all(missing.values())
 kind={};rows=[];mom=[];cols=[];maxcost=0
 for k,(rr,flux,tau,remaining) in sorted(s.records.items()):
  idx=len(cols);cols.append([*flux,*tau,remaining]);maxcost=max(maxcost,A.BUDGET-remaining)
  for t,r,area,j,b,kind0,cost,M in rr:
   if kind0 not in kind:kind[kind0]=len(kind)
   rows.append([idx,t,r,area,j,b,kind[kind0],cost]);mom.append(M)
 n=np.asarray(rows);moms=np.asarray(mom);counts={k:int(np.sum(n[:,6]==v))for k,v in kind.items()}
 print(name,mode,timing,counts,'flux',diff['optDelta']['abs']/a['record'][0],flush=True)
 # Chunk 500 rows to respect cap (each 37x3 float64). Exact and surrogate moments retained independently.
 for i in range(0,len(n),500):
  dest=P/f'{name}-{mode}-rows-{i//500}.npz';np.savez_compressed(dest,rows=n[i:i+500],mom=moms[i:i+500]);assert dest.stat().st_size<800000
 dest=P/f'{name}-{mode}-columns.npz';np.savez_compressed(dest,cols=np.asarray(cols))
 keep={k:v for k,v in f.items()if k in (*KEYS,'ASR','OLR','layerHeat','surfaceHeat','deepHeat','optTau','optDelta','phaseChange','phaseBorn','phaseRelease','frozen','rad_dq')}
 dest=P/f'{name}-{mode}-state.npz';np.savez_compressed(dest,**keep);assert dest.stat().st_size<800000
 report=dict(sourceSha=sha(path),mode=mode,timing=timing,counts=counts,kinds=kind,maxBudget=maxcost,fields=diff,omittedHashesEqual=missing,actualFluxErrorWm2={k:diff[k]['abs']/a['record'][0]for k in ('ASR','OLR','layerHeat','surfaceHeat','optDelta')if k in diff},columns=len(cols),cohorts=len(rows))
 (P/f'{name}-{mode}.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
 return report
if __name__=='__main__':run(*sys.argv[1:])
