"""Actual Q162 finite-cohort complete step with bounded hybrid optical provider.
Frozen q/explicit I/N at actual optical handoff, same sequential sums and all dynamics."""
from pathlib import Path
import numpy as np,json,time,statistics,threading,contextlib,hashlib,sys,gc,math,psutil,resource
import table as tab
P=tab.P;D=tab.D;X=tab.X;E=tab.E
sys.path.insert(0,str(D/'Q-162'));import cohorts as K
assert K.O is X.O
O=K.O;C=K.C;Q=K.Q
BASE=K.optical_column;G=K.multicol.__globals__;OLD=G['properties'];assert OLD is X.BASE
KEYS=('q','s','I','N','U','Ng')
sha=tab.sha
def bits(a,b):
 a,b=np.asarray(a),np.asarray(b);return a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()
def flat(out):
 return dict(**dict(zip(KEYS,out[:6])),frozen=out[7],**out[6])
def load(path):
 p=D/'Q-162'/path;n=path.split('-')[0]
 if 'resume'in n:
  cfg=json.loads((p.parent/(n+'.json')).read_text());j=0 if '-first' in path else cfg['steps']-1;offset=cfg['offset'];meta=next(v for v in cfg['archives']if v['name']==path)
 else:
  prefix=json.loads((p.parent/'prefix-manifest.txt').read_text());meta=prefix['sample'];assert meta['name']==path;cfg=json.loads((p.parent/'cohortfastresume.json').read_text());j=0;offset=0
 assert sha(p)==meta['sha256']
 with np.load(p,allow_pickle=False)as f:a={k:f[k].copy()for k in f.files}
 m,z,*_=C.q101.inputs();kw=dict(var=cfg['var'],bins=cfg['bins'],alpha=cfg['alpha'],broad=True,reverse=bool((j+offset)%2))
 return a,m,z,kw,meta
def prior(A,meta,out):
 f=flat(out);n=0
 for k,v in f.items():
  if k in A:assert bits(np.asarray(v,dtype='<f8'),A[k]),k
  else:
   x=meta['omitted'][k];assert list(np.shape(v))==x['shape'] and hashlib.sha256(np.asarray(v,dtype='<f8').tobytes()).hexdigest()==x['sha256'],k
  n+=1
 return n
def scope(mode,table,records):
 # Thread-local provider sees each row's actual finite area and shared budget.
 # Original multicol summation order unchanged, no dropped bin or special
 # temperature/radius rounding. Q162 drag/phase/optical guards unchanged.
 return Provider(mode,table,records)
class Provider:
 def __init__(self,mode,table,records):
  self.mode=mode;self.table=table;self.records=records;self.loc=threading.local();self.lock=threading.Lock()
 def __enter__(self):
  assert K.optical_column is BASE and G['properties']is OLD;X.reset()
  O.lib();O.q125();X.fixed(1);K.optical_column=self.column;G['properties']=self.prop;return self
 def __exit__(self,*_):
  K.optical_column=BASE;G['properties']=OLD
 def column(self,Ts,T,q,I,N,S,mu,alb):
  items=[]
  for j in range(2):
   for k in np.flatnonzero(I[j]>0):
    r=float(K.radius(I[j,k],N[j,k])*1e6);aa=N[j,k]*math.pi*(r*1e-6)**2;items.append((float(T[j]),r,float(aa),j,int(k)))
  self.loc.items=items;self.loc.pos=0;self.loc.remaining=tab.BUDGET;self.loc.rows=[]
  key=hashlib.sha256(np.asarray(q,dtype='<f8').tobytes()+np.asarray(I,dtype='<f8').tobytes()+np.asarray(N,dtype='<f8').tobytes()).hexdigest()
  y=BASE(Ts,T,q,I,N,S,mu,alb);assert self.loc.pos==len(items)
  with self.lock:
   assert key not in self.records,'ambiguous actual column identity';self.records[key]=dict(items=self.loc.rows,remaining=self.loc.remaining,flux=np.array(y[0]),tau=np.array(y[1]['sw'][:,0]))
  return y
 def prop(self,T,r,source):
  i=self.loc.pos;tt,rr,area,j,k=self.loc.items[i];assert (T,r)==(tt,rr),(T,r,tt,rr);self.loc.pos=i+1
  if self.mode=='exact':M=None;kind='exact';cost=0.;cell=None
  else:M,kind,cost,cell=self.table.lookup(T,r,area,self.loc.remaining,self.mode)
  if M is None:sw,b,tail=X.batch_original(T,r,source);M=np.vstack((sw,b,tail));kind='exact-'+kind if kind!='exact'else'exact'
  else:sw,b,tail=M[0],M[1:-1],M[-1];self.loc.remaining-=cost
  self.loc.rows.append((T,r,area,j,k,kind,cost,M.copy(),None if cell is None else cell['bounds']))
  return sw,b,tail
def run(A,m,z,kw,table,mode):
 records={};proc=psutil.Process();gc.collect();rss0=proc.memory_info().rss;rss=[rss0];stop=threading.Event()
 def sample():
  while not stop.wait(.02):rss.append(proc.memory_info().rss)
 tr=threading.Thread(target=sample);tr.start();t0=time.process_time();w=time.perf_counter()
 try:
  with scope(mode,table,records):out=K.run_step(*(A[k+'0']for k in KEYS),z,m,A['record'],C.OMEGA,**kw)
 finally:
  cpu=time.process_time()-t0;wall=time.perf_counter()-w;stop.set();tr.join();rss.append(proc.memory_info().rss)
 n=sum(len(v['items'])for v in records.values());info=dict(cpu=cpu,wall=wall,rssInitial=rss0,rssPeak=max(rss),rssFinal=rss[-1],rssSamples=len(rss),maxRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,columns=len(records),positiveCohorts=n)
 return out,records,info
def compare(base,other,B,A,dt):
 b,f=flat(base),flat(other);assert b.keys()==f.keys();diff={}
 for k,x in b.items():
  y=f[k];d=np.max(abs(np.asarray(y)-np.asarray(x)),initial=0);scale=max(1e-30,float(np.max(abs(np.asarray(x)),initial=0)));diff[k]=dict(abs=float(d),relativeToMax=float(d/scale),bitwise=bits(x,y))
 assert B.keys()==A.keys();kinds={};err={};cert=0;emp=0;maxFlux=0.;maxTau=0;violations=[];maxWeighted=0.;maxColumnBudget=0.;samples=[]
 for key,b in B.items():
  c=A[key];assert len(b['items'])==len(c['items']);maxFlux=max(maxFlux,float(np.max(abs(b['flux']-c['flux']))));maxTau=max(maxTau,float(np.max(abs(b['tau']-c['tau']))));budget=0.;errsum=np.zeros((37,3))
  for x,y in zip(b['items'],c['items']):
   assert x[:5]==y[:5];T,r,area,j,k,kind,cost,app,cell=y;ref=x[7];E0=abs(app-ref);maxabs=float(E0.max());weighted=maxabs*area;budget+=cost;errsum+=E0*area;kinds[kind]=kinds.get(kind,0)+1;err[kind]=max(err.get(kind,0.),maxabs)
   if kind.startswith('exact'):assert bits(ref,app)
   else:
    cert+=kind=='finite-bound';emp+=kind=='empirical';maxWeighted=max(maxWeighted,weighted)
    if weighted>cost+1e-18:violations.append(dict(T=T,r=r,area=area,kind=kind,cost=cost,error=weighted,cell=cell))
   samples.append((T,r,area,j,k,kind,cost,ref,app,cell))
  assert budget<=tab.BUDGET+1e-18;maxColumnBudget=max(maxColumnBudget,budget)
 return dict(fields=diff,kinds=kinds,maxMomentError=err,maxWeightedMomentError=maxWeighted,maxColumnBudget=maxColumnBudget,maxColumnFluxWm2=maxFlux,maxTauError=maxTau,violations=violations,finiteAccepted=cert,empiricalAccepted=emp,actualFluxErrorWm2={k:diff[k]['abs']/dt for k in ('ASR','OLR','layerHeat','surfaceHeat','optDelta')},samples=samples)
def save(name,vals):
 f=P/(name+'.npz');np.savez_compressed(f,**vals);assert f.stat().st_size<800000;return dict(file=f.name,bytes=f.stat().st_size,sha256=sha(f),arrays={k:dict(shape=list(np.shape(v)),sha256=hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest())for k,v in vals.items()})
def record_samples(name,co):
 samples=co.pop('samples');kinds=sorted(co['kinds']);coords=np.asarray([[*x[:5],kinds.index(x[5]),x[6]]for x in samples]);ref=np.asarray([x[7]for x in samples]);app=np.asarray([x[8]for x in samples]);cell=np.asarray([x[9]if x[9] else[-1]*4 for x in samples])
 return dict(kinds=kinds,archive=save(name+'-queries',dict(coords=coords,ref=ref,approx=app,cell=cell)))
def atomic_write(R):
 f=P/'stage-results.json';t=P/'stage-results.tmp';t.write_text(json.dumps(R,indent=2,allow_nan=False)+'\n');t.replace(f)
def same(a,b):
 for k,x in flat(a).items():assert bits(x,flat(b)[k]),k
def main():
 table=tab.Table();R=dict(scope='Actual Q162 full step with optical-only table surrogate, exact fallback. Actual errors measured, no universal nonlinear bound.',tableSHA=tab.sha(P/'table.npz'),budget=tab.BUDGET,cases={},status='running')
 # Held-out late actual stage not used in table design. First actual stage
 # also evaluated independently (same accepted checkpoint; no trajectory).
 for path in ('cohortfastresume-last.npz','cohortfastresume-first.npz','cohortfast-first.npz'):
  A,m,z,kw,meta=load(path);name=path.replace('.npz','');base,B,t=run(A,m,z,kw,table,'exact');fields=prior(A,meta,base);row=dict(source='Q-162/'+path,sourceSHA=sha(D/'Q-162'/path),archiveFieldsExact=fields,params=kw,exactTiming=[t],comparisons={});R['cases'][name]=row
  print('EXACT',name,t,flush=True)
  for mode in ('finite','hybrid')if path=='cohortfastresume-last.npz'else ('hybrid',):
   app,V,t=run(A,m,z,kw,table,mode);co=compare(base,app,B,V,float(A['record'][0]));row['comparisons'][mode]=dict(**co,timing=[t]);row['comparisons'][mode]['queryArchive']=record_samples(name+'-'+mode,row['comparisons'][mode]);print('APPROX',name,mode,t,co['kinds'],'FLUX',co['maxColumnFluxWm2'],'violations',len(co['violations']),flush=True)
   # Full source outputs compressed into separate exact/approx archives,
   # keep essential state/led arrays; omitted field errors in JSON.
   keep=set((*KEYS,'frozen','ASR','OLR','layerHeat','surfaceHeat','deepHeat','optTau','optDelta','phaseChange','phaseBorn','phaseRelease','rad_dq','fallCohortI','groundCohortI'))
   row['comparisons'][mode]['outputArchive']=save(name+'-'+mode+'-state',{k:v for k,v in flat(app).items()if k in keep})
   row['comparisons'][mode]['goActual']=not co['violations'] and co['maxColumnFluxWm2']<=.01 and co['fields']['q']['abs']<=2.0 and co['fields']['s']['abs']<=2.0 and co['fields']['N']['relativeToMax']<=1e-5
   atomic_write(R)
  row['exactOutputArchive']=save(name+'-exact-state',{k:v for k,v in flat(base).items()if k in keep});atomic_write(R)
  if path=='cohortfastresume-last.npz':
   # Paired 3 cold-coordinate repetitions exact vs finite+hybrid, rotated.
   # One complete original pair is already measured above; two additional
   # rounds choose best validated policy (cert-only if hybrid fails).
   selected='hybrid'if row['comparisons']['hybrid']['goActual']else'finite';row['selected']=selected
   refs=app if selected=='hybrid'else None
   for order in ((selected,'exact'),('exact',selected)):
    for mode in order:
     out,S,t=run(A,m,z,kw,table,mode)
     if mode=='exact':same(base,out);row['exactTiming'].append(t)
     else:
      co=compare(base,out,B,S,float(A['record'][0]));assert co['kinds']==row['comparisons'][mode]['kinds'] and co['maxColumnFluxWm2']==row['comparisons'][mode]['maxColumnFluxWm2'];row['comparisons'][mode]['timing'].append(t)
     print('PAIR',mode,t,flush=True);atomic_write(R)
   xx=row['comparisons'][selected]['timing'];bb=row['exactTiming'];row['medians']={k:{f:statistics.median(v[f]for v in rows)for f in ('cpu','wall','rssPeak')}for k,rows in [('exact',bb),(selected,xx)]};row['selectedRatio']={f:row['medians'][selected][f]/row['medians']['exact'][f]for f in ('cpu','wall')};atomic_write(R)
 R['status']='complete';atomic_write(R)
if __name__=='__main__':main()
