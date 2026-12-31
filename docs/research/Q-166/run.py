"""Actual Q156 late-stage paired full coupled benchmark, durable partial results."""
from pathlib import Path
import numpy as np,json,time,statistics,threading,resource,hashlib,sys,gc,math,psutil
import accel as a
P=a.P;D=a.D
def save(name,items):
 p=P/(name+'.npz');np.savez_compressed(p,**items);assert p.stat().st_size<800000;return dict(file=p.name,size=p.stat().st_size,sha256=a.sha(p),arrays={k:dict(shape=list(np.shape(v)),sha256=hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest())for k,v in items.items()})
def store(rep):
 p=P/'results.json';tmp=P/'results.tmp';tmp.write_text(json.dumps(rep,indent=2,allow_nan=False)+'\n');tmp.replace(p)
def meas(A,m,z,alpha,method,threads,grid=False,reset=True):
 gc.collect();proc=psutil.Process();initial=proc.memory_info().rss;rss=[initial];cpu0=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;stop=threading.Event()
 def sample():
  while not stop.wait(.02):rss.append(proc.memory_info().rss)
 t=threading.Thread(target=sample);t.start();st=time.process_time();w=time.perf_counter()
 try:out,cache=a.evaluate(A,m,z,alpha,method,threads,grid,reset)
 finally:
  cpu=time.process_time()-st;wall=time.perf_counter()-w;stop.set();t.join();rss.append(proc.memory_info().rss)
 return out,dict(cpu=cpu,wall=wall,cache=cache,rssInitial=initial,rssSampleMax=max(rss),rssFinal=rss[-1],rssSamples=len(rss),processMaxRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,processMaxRSSBeforeKiB=cpu0)
def native_dimensions(out,A,z):
 # Dimensional workspace estimate from archived actual post-fall q/N;
 # exact q arithmetic may differ in last bit on reconstructed increment,
 # no claim instrumented native allocator. No physics state changed.
 led=out[4];q=A['q0']+led['mix_dq']+led['fall_dq'];_,geo=a.K.K.K.geom(q,z,a.E.p)
 R=led['optRadius']*1e6;mx=dict(maxNodes=0,maxSolarNodes=0,maxN=0,maxK=0,maxOriginalArraysBytes=0,maxGridEntryBytes=0)
 rr=[]
 for i,j in np.argwhere(R>0):
  r=float(R[i,j]);T=float(geo['T'][i,j]);rr.append(r)
  sw,w=a.X.ORIG_SOLAR(r,1) if hasattr(a.X,'ORIG_SOLAR')else a.ORIG_SOLAR(r,1);bl=a.X.fixed(1);lam=np.concatenate([sw,*[x[0]for x in bl]])
  n,k=a.O.ri(T,lam);x=2*math.pi*r/lam;mask=x>=.001;x=x[mask];m=np.abs((n+1j*k)[mask]*x);N=np.ceil(x+4*np.cbrt(x)+2).astype(int);K=np.maximum(N+30,np.ceil(m+30).astype(int))
  mx['maxNodes']=max(mx['maxNodes'],len(lam));mx['maxSolarNodes']=max(mx['maxSolarNodes'],len(sw));mx['maxN']=max(mx['maxN'],int(N.max()));mx['maxK']=max(mx['maxK'],int(K.max()));mx['maxOriginalArraysBytes']=max(mx['maxOriginalArraysBytes'],int(np.max(16*(K+1+2*(N+1)))));mx['maxGridEntryBytes']=max(mx['maxGridEntryBytes'],sw.nbytes+w.nbytes)
 # Domain bound for exact radius-grid cache at maximum permitted r, refine1.
 sw,w=a.ORIG_SOLAR(100.,1);mx['gridMaxEntries']=16;mx['gridRawUpperBoundBytes']=16*(sw.nbytes+w.nbytes);mx['fixedQuadratureBytes']=sum(x.nbytes for b in a.X.fixed(1)for x in b);mx['archiveRadiusProductUnique']=len(set(rr));mx['activeLayers']=len(rr);return mx
def caseinfo(path,A,m,z,al,meta,out):
 n=a.prior(A,meta,out);L=out[4]
 return dict(source='Q-156/'+path,sourceSHA=a.sha(D/'Q-156'/path),alpha=al,record=A['record'].tolist(),cloudCells=int(L['optActive'].sum()),activeLayers=int(np.count_nonzero(L['optRadius'])),maxRadius=float(L['optRadius'].max()*1e6),maxEndRadius=float(L['end_radius'].max()*1e6),matchedFields=n,fullHashes=a.digest(out),nativeDimensions=native_dimensions(out,A,z))
def keep(path,A,out):
 # All original packed/raw source fields plus complete actual stage ledger,
 # if compressed bundle fits 800KB. Input/output states untouched.
 pack=dict(record=A['record'],**{k:A[k]for k in ('q0','s0','N0','Ng0')},**a.flat(out));return save(path.replace('.npz','')+'-exact',pack)
def med(times):
 return {k:{f:statistics.median(v[f]for v in rows)for f in ('cpu','wall','rssSampleMax')}for k,rows in times.items()if len(rows)}
def run():
 rep=dict(scope='Actual Q156 full coupled sampled stages, Q160 exact batch and ordered Q156 parallel columns, no change to physical domain',sourceSHA=a.SOURCE,cacheSHA=a.CACHE,primary={},holdout={},guard=None,status='running')
 path='heldslowresume-last.npz';A,m,z,al,meta=a.actual(path)
 modes={'direct3':('base',3,False),'batch1':('batch',1,False),'batch2':('batch',2,False),'batch3':('batch',3,False),'batch4':('batch',4,False)}
 # Balanced rotations; all cold coordinate properties and radius-grid caches reset.
 orders=[('direct3','batch1','batch2','batch3','batch4'),('batch3','batch4','batch1','batch2','direct3'),('batch2','batch1','direct3','batch4','batch3')]
 times={k:[]for k in modes};rep['primary']['times']=times;rep['primary']['orders']=[list(o)for o in orders];ref=None
 for i,order in enumerate(orders):
  for mode in order:
   out,t=meas(A,m,z,al,*modes[mode])
   n=a.prior(A,meta,out)
   if ref is None:
    ref=out;rep['primary'].update(caseinfo(path,A,m,z,al,meta,out));rep['primary']['archive']=keep(path,A,out)
   else:a.same(ref,out)
   times[mode].append(t);rep['primary']['medians']=med(times);store(rep)
   print('PRIMARY',i,mode,'CPU',t['cpu'],'wall',t['wall'],'RSS',t['rssSampleMax'],'cache',t['cache'],flush=True)
 M=rep['primary']['medians'];rep['primary']['wallRatio']={k:M[k]['wall']/M['direct3']['wall']for k in M};rep['primary']['cpuRatio']={k:M[k]['cpu']/M['direct3']['cpu']for k in M}
 chosen=min((k for k in M if k.startswith('batch')),key=lambda k:M[k]['wall']);rep['primary']['bestMeasuredWall']=chosen;nthr=modes[chosen][1]
 # True actual repeated radius grid at main case: same output, exact key,
 # one diagnostic pass; three paired timing repetitions on distinct late fast.
 out,t=meas(A,m,z,al,'batch',nthr,True);a.same(ref,out);a.prior(A,meta,out);rep['primary']['gridDiagnostic']=t;store(rep);print('GRID PRIMARY',t,flush=True)
 path='heldfastresume-last.npz';A,m,z,al,meta=a.actual(path);out,t=meas(A,m,z,al,'base',3);a.prior(A,meta,out)
 ref=out;row=caseinfo(path,A,m,z,al,meta,out);row['originalTiming']=t;row['archive']=keep(path,A,out);times2={'plain':[],'grid':[]};row['times']=times2;rep['holdout'][path]=row;store(rep)
 for order in (('plain','grid'),('grid','plain'),('plain','grid')):
  for method in order:
   out,t=meas(A,m,z,al,'batch',nthr,method=='grid');a.same(ref,out);a.prior(A,meta,out);times2[method].append(t);row['medians']=med(times2);store(rep);print('GRID HOLDOUT',method,t['cpu'],t['wall'],t['cache'],flush=True)
 row['gridWallRatio']=row['medians']['grid']['wall']/row['medians']['plain']['wall'];row['gridCPURatio']=row['medians']['grid']['cpu']/row['medians']['plain']['cpu'];store(rep)
 # Actual heldslow different earlier stage, exact archive/omitted hashes.
 path='heldslowresume-step0.npz';A,m,z,al,meta=a.actual(path);out,t=meas(A,m,z,al,'batch',nthr,False);a.prior(A,meta,out);row=caseinfo(path,A,m,z,al,meta,out);row['timing']=t;row['archive']=keep(path,A,out);rep['holdout'][path]=row;store(rep);print('EXACT HELDOUT',path,t,flush=True)
 # Existing real next-step failure, exact original guard >100um; preserve
 # inputs and scope, do not advance state. This is not a new experiment.
 path='heldfastresume-last.npz';A,m,z,al,meta=a.actual(path);prior=json.loads((D/'Q-156/heldfastresume.json').read_text())['failure'];args=[A[k].copy()for k in ('q','s','N','Ng')];old=[x.copy()for x in args]
 try:
  with a.scope('batch',nthr):a.E.run_step(*args,z,m,prior['record'],a.C.OMEGA,alpha=al,broadband=True)
 except (ValueError,RuntimeError,ArithmeticError)as ex:
  assert type(ex).__name__==prior['type']and str(ex)==prior['message']and all(a.bits(x,y)for x,y in zip(args,old));rep['guard']=dict(source=path,record=prior['record'],message=str(ex),type=type(ex).__name__,inputUnchanged=True)
 else:raise AssertionError('original next-step guard accepted')
 rep['status']='complete';store(rep);print('FINAL',rep['guard'],flush=True)
if __name__=='__main__':run()
