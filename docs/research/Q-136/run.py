"""Actual Q126 execution with exact Q130+Q101 optical batching and Q108 geometry reuse.
Run measured archived stages before complete trajectories; save no file outside Q136.
"""
from pathlib import Path
import inspect,json,hashlib,time,statistics,tracemalloc,gc,cProfile,pstats,contextlib
import numpy as np
import accelerated as opt
P=Path(__file__).resolve().parent;D=P.parent;driver=opt.driver;x=opt.x;m=opt.coupled;sha=lambda b:hashlib.sha256(b).hexdigest()

def bits(a,b):
 a,b=np.asarray(a),np.asarray(b);return a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()
def digest(fields):
 h=hashlib.sha256()
 for k in sorted(fields):
  v=np.asarray(fields[k]);h.update(k.encode()+b'\0'+str(v.dtype).encode()+b'\0'+str(v.shape).encode()+b'\0'+np.ascontiguousarray(v).tobytes())
 return h.hexdigest()
def full_digest(q,s,led,d,now=None):
 h=dict(state=digest({'q':q,'s':s}),ledger=digest(led),diagnostic=digest(d))
 if now is not None:h['book']=digest(now)
 return h

def same_step(a,b,k):
 for i in (0,1):assert bits(a[i],b[i]),(k,i,float(np.max(abs(a[i]-b[i]))))
 for i in (2,3):
  assert a[i].keys()==b[i].keys()
  for key in a[i]:assert bits(a[i][key],b[i][key]),(k,i,key,float(np.max(abs(np.asarray(a[i][key])-np.asarray(b[i][key])))))

def prior_sources(family):
 path=D/('Q-126' if family=='cloud' else 'Q-120');name='seeded_cloud10800' if family=='cloud' else 'seeded10800_dt100';r=json.loads((path/'results.json').read_text());case=next(c for c in r['cases'] if c['name']==name)
 return path,name,case,r['archive'][name]

def archived_stages(family):
 path,name,case,packs=prior_sources(family);q,s,z,mesh,p0,*_=x.init('cold_seed');samples=[];sources={}
 for j,meta in enumerate(packs):
  f=path/meta['name'];sources[str(f.relative_to(D))]=sha(f.read_bytes());assert sources[str(f.relative_to(D))]==meta['sha256']
  if j==0:continue
  with np.load(f,allow_pickle=False)as v:samples.append({key:v[key].copy()for key in v.files})
 return (z,mesh,p0),samples,case,sources

def run_sample(init,samples,cfg,omega,clouds,mode,*,save=False):
 z,mesh,p0=init;out=[];hashes=[];start=time.process_time();wall=time.perf_counter();stepcpu=0.
 with opt.scoped(p0,clouds=clouds,candidate=(mode!='baseline'),cache=(mode=='combined'))as stats:
  for st in samples:
   t=time.process_time();q,s,led,d=m.step(st['pre_q'],st['pre_s'],z,mesh,st['record'],omega,p0=p0,**cfg);stepcpu+=time.process_time()-t
   if save:out.append((q,s,led,d));hashes.append(full_digest(q,s,led,d))
 ret=dict(cpu=time.process_time()-start,stepCPU=stepcpu,wall=time.perf_counter()-wall)
 return ret,out,hashes,stats

def sample_bench():
 report={}
 for family in ('cloud','clear'):
  init,samples,case,sources=archived_stages(family);cfg={k:v for k,v in case['config'].items() if k not in ('scenario','seed','eps','velocity')};omega=case['omega'];clouds=family=='cloud';modes=['baseline','batch','combined'];runs={}
  for mode in modes:runs[mode]=run_sample(init,samples,cfg,omega,clouds,mode,save=True)
  for j,old in enumerate(samples):
   b=runs['baseline'][1][j]
   for mode in modes[1:]:same_step(b,runs[mode][1][j],(family,j,mode))
   q,s,led,d=b
   assert bits(q,old['post_q']) and bits(s,old['post_s']) and bits(d['qlocal'],old['qlocal'])
   for k,v in led.items():assert bits(np.asarray(v,dtype='<f8'),old[k]),(family,j,k)
  expected=runs['baseline'][2];assert all(runs[k][2]==expected for k in modes)
  timings={k:[]for k in modes}
  for rep in range(3):
   for k in ((0,1,2),(2,1,0),(1,0,2))[rep]:
    mode=modes[k];tt,_,_,_=run_sample(init,samples,cfg,omega,clouds,mode);timings[mode].append(tt)
  mem={};profile={}
  # Separate tracemalloc and profile of one actual last sampled full step.
  for mode in modes:
   gc.collect();tracemalloc.start();tracemalloc.reset_peak();_,rr,_,_=run_sample(init,samples[-1:],cfg,omega,clouds,mode,save=True);cur,peak=tracemalloc.get_traced_memory();tracemalloc.stop();mem[mode]=dict(current=cur,peak=peak,returned_array_bytes=sum(np.asarray(v).nbytes for v in (rr[0][0],rr[0][1],*rr[0][2].values(),*rr[0][3].values())))
   pr=cProfile.Profile();pr.enable();run_sample(init,samples[-1:],cfg,omega,clouds,mode);pr.disable();st=pstats.Stats(pr);target={'step','fast_step','geometry','fast_geometry','cached','equilibrium','fast_equilibrium','ground_exchange','exchange','heat','cloud_heat','spectral','moist_lw','lw','sw','sw_slab','expm','surface_decode','fast_surface_decode','account','book','brentq'};rows={}
   for (f,l,name),(cc,nc,tt,ct,_) in st.stats.items():
    if name in target:
     key=Path(f).name+':'+name;vv=rows.setdefault(key,dict(calls=0,self_s=0.,inclusive_s=0.));vv['calls']+=nc;vv['self_s']+=tt;vv['inclusive_s']+=ct
   profile[mode]=dict(totalCalls=st.total_calls,totalProfileS=st.total_tt,functions=rows)
  med={k:{v:statistics.median(r[v]for r in rows)for v in ('cpu','stepCPU','wall')}for k,rows in timings.items()};ratio={k:med[k]['cpu']/med['baseline']['cpu']for k in modes[1:]}
  report[family]=dict(sourceSHA=sources,sampledSteps=case['sampledSteps'],cnf=cfg,omega=omega,hashes=expected,timings=timings,medians=med,ratio=ratio,memory=mem,profile=profile,geometry=runs['combined'][3]);print('BENCH',family,med,ratio,runs['combined'][3],flush=True)
  (P/'benchmark.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
 return report

def trajectory(name,scenario,sec,dt,*,clouds=True,candidate=True,cache=False,adaptive=False,checkpoint=False):
 # Reuse actual Q126 run source; change only scope, output dir, and add
 # per-stage full led/d/book digests and CPU time. All forcing/step/budget,
 # samples, fail-closed and adaptive retry logic stay identical.
 source=inspect.getsource(driver.run)
 def one(old,new):
  nonlocal source
  assert source.count(old)==1,old;source=source.replace(old,new)
 one('timeStep=0.;failure=None','timeStep=0.;cpuStep=0.;fullDigests=[];failure=None')
 one('start=time.perf_counter()','start=time.perf_counter();cpuStart=time.process_time()')
 # both accepted and rejected attempted timings; failed attempt changes no state
 assert source.count('timeStep+=time.perf_counter()-start')==2
 source=source.replace('timeStep+=time.perf_counter()-start','timeStep+=time.perf_counter()-start;cpuStep+=time.process_time()-cpuStart')
 one("digest.append(hashlib.sha256(np.asarray(q,dtype='<f8').tobytes()+np.asarray(s,dtype='<f8').tobytes()).hexdigest())","digest.append(hashlib.sha256(np.asarray(q,dtype='<f8').tobytes()+np.asarray(s,dtype='<f8').tobytes()).hexdigest());fullDigests.append(_full_digest(q,s,led,d,now))")
 one('stepWallSeconds=timeStep,flows=', 'stepWallSeconds=timeStep,stepCPUSeconds=cpuStep,fullDigests=fullDigests,flows=')
 G=dict(driver.run.__globals__);G.update(P=P,_full_digest=full_digest)
 stats={}
 @contextlib.contextmanager
 def scope(pp,*,clouds=True,fast=True):
  with opt.scoped(pp,clouds=clouds,fast=fast,candidate=candidate,cache=cache)as ss:yield
  stats.update(ss)
 G['scoped']=scope;exec(compile(source,'<actual Q126 run + exact scope and digests>','exec'),G)
 out,fields,stages=G['run'](name,scenario,sec,dt,clouds=clouds,fast=True,adaptive=adaptive,checkpoint=checkpoint);out['geometryReuse']=stats;return out,fields,stages

def trajectory_compare(a,b):
 out,fields,stages=a;oo,ff,ss=b
 assert out['status']==oo['status'] and out['seconds']==oo['seconds'] and out['acceptedDigests']==oo['acceptedDigests'] and out['fullDigests']==oo['fullDigests']
 for k,v in fields.items():assert bits(v,ff[k]),k
 for j,(aa,bb) in enumerate(zip(stages,ss)):
  for k,v in aa.items():assert bits(v,bb[k]),(j,k)

def compare_prior(family,result):
 path,name,case,packs=prior_sources(family);o,f,s=result;assert o['seconds']==case['seconds'] and o['steps']==case['steps'] and o['acceptedDigests']==case['acceptedDigests'] and o['sampledSteps']==case['sampledSteps']
 with np.load(path/(name+'-cumulative.npz'),allow_pickle=False)as b:
  for k,v in f.items():assert bits(np.asarray(v,dtype='<f8'),b[k]),(family,'cumulative',k,float(np.max(abs(np.asarray(v)-b[k]))))
 for j,stage in enumerate(s):
  with np.load(path/(name+f'-stage{j}.npz'),allow_pickle=False)as b:
   for k,v in stage.items():assert bits(np.asarray(v,dtype='<f8'),b[k]),(family,j,k)

def save(name,result,keep='all'):
 o,f,s=result;meta=[x.write_npz(P/(name+'-cumulative.npz'),f)]
 selected=list(range(len(s))) if keep=='all' else [0,len(s)-1] if len(s)>1 else [0]
 for j in selected:meta.append(x.write_npz(P/(name+f'-stage{j}.npz'),s[j]))
 for q in meta:assert q['size']<800000
 return meta

def full():
 report=dict(scope='Actual Q126 cloudy and clear, Q130 batch + bounded geometry reuse, unchanged physics',sourceSHA=opt.EXPECTED,cases={},archive={})
 for family in ('cloud','clear'):
  name='seeded_'+family+'10800';cand=trajectory(name,'cold_seed',10800.,100.,clouds=family=='cloud',candidate=True,cache=False,checkpoint=True)
  compare_prior(family,cand);o,f,s=cand;o['baselineAllFullDigestsMatch']=None;o['priorArchiveExact']=True
  report['cases'][name]=o;report['archive'][name]=save(name,cand,keep='last');(P/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
  for suffix in ('.checkpoint.npz','.checkpoint.json'):(P/(name+suffix)).unlink(missing_ok=True)
  print('FULL ARCHIVE EXACT',name,o['stepCPUSeconds'],flush=True)
  base=trajectory(name,'cold_seed',10800.,100.,clouds=family=='cloud',candidate=False);trajectory_compare(base,cand);oo=base[0];o['baseStepCPUSeconds']=oo['stepCPUSeconds'];o['baseStepWallSeconds']=oo['stepWallSeconds'];o['baselineAllFullDigestsMatch']=True;(P/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
  print('FULL EXACT',name,o['stepCPUSeconds'],oo['stepCPUSeconds'],o['geometryReuse'],flush=True)
 return report

def sol():
 report=json.loads((P/'results.json').read_text());name='seeded_cloud_sol';cand=trajectory(name,'cold_seed',m.q101.q83.SOL,200.,candidate=True,adaptive=True,checkpoint=True);o=cand[0];o['priorArchiveExact']=None;o['baselineAllFullDigestsMatch']=None
 report['cases'][name]=o;report['archive'][name]=save(name,cand,keep='last');(P/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
 for suffix in ('.checkpoint.npz','.checkpoint.json'):(P/(name+suffix)).unlink(missing_ok=True)
 print('SOL',o['seconds'],o['status'],o['failure'],o['stepCPUSeconds'],o['geometryReuse'],flush=True)
if __name__=='__main__':
 import sys
 mode=sys.argv[1] if len(sys.argv)>1 else 'all'
 if mode in ('all','bench'):sample_bench()
 if mode in ('all','full'):full()
 if mode in ('all','sol'):sol()
