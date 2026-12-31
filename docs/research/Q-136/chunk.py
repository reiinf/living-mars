"""Optional reduced scratch clear-wet spectral chunk, exact stage comparison."""
from pathlib import Path
import run as r,accelerated as opt
import json,time,statistics,tracemalloc,gc,numpy as np
P=Path(__file__).resolve().parent

def run(init,samples,cfg,omega,clouds,chunk):
 z,mesh,p0=init;out=[];t=time.process_time();wall=time.perf_counter()
 with opt.scoped(p0,clouds=clouds,candidate=True,cache=False,wet_chunk=chunk):
  for s in samples:out.append(opt.coupled.step(s['pre_q'],s['pre_s'],z,mesh,s['record'],omega,p0=p0,**cfg))
 return out,dict(cpu=time.process_time()-t,wall=time.perf_counter()-wall)
report={}
for fam in ('cloud','clear'):
 init,samples,case,sources=r.archived_stages(fam);cfg={k:v for k,v in case['config'].items()if k not in ('scenario','seed','eps','velocity')};omega=case['omega'];clouds=fam=='cloud';modes={'full':None,'wet64':64};runs={k:[]for k in modes};base,_=run(init,samples,cfg,omega,clouds,None)
 for i in range(3):
  for k in ('full','wet64') if i%2==0 else ('wet64','full'):
   a,t=run(init,samples,cfg,omega,clouds,modes[k]);
   for j,(b,c) in enumerate(zip(base,a)):r.same_step(b,c,(fam,k,j))
   runs[k].append(t)
 mem={}
 for k in modes:
  gc.collect();tracemalloc.start();tracemalloc.reset_peak();a,_=run(init,samples[-1:],cfg,omega,clouds,modes[k]);cur,peak=tracemalloc.get_traced_memory();tracemalloc.stop();mem[k]=dict(current=cur,peak=peak);r.same_step(base[-1],a[0],fam)
 med={k:{f:statistics.median(v[f]for v in rows)for f in ('cpu','wall')}for k,rows in runs.items()};report[fam]=dict(timings=runs,medians=med,ratio=med['wet64']['cpu']/med['full']['cpu'],memory=mem,fullDigests=[r.full_digest(*x)for x in base]);print(fam,med,mem,flush=True)
 (P/'chunk.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
