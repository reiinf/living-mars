"""Repeated interleaved process CPU measurements, raw-state logging disabled."""
import json,statistics,hashlib,time
from pathlib import Path
import run
D=json.load(open('results.json'));out={}
for mode in ('thermal','air'):
 for tag,dx,fac,dt in (('base',.25,2,.6),('finegrid',.125,4,.3)):
  rows={k:[] for k in ('fine','coarse','adaptive')};wall={k:[]for k in rows}
  for n in range(3):
   keys=list(rows);keys=keys[n:]+keys[:n]
   for k in keys:
    t=time.perf_counter();mesh,f,r=run.case(dx,1 if k=='fine'else fac,False,mode,dt,k=='adaptive',retain_raw=False);wall[k].append(time.perf_counter()-t);rows[k].append(r['CPU_s']);ref=D['cases'][mode+'_'+tag+'_'+k]
    assert r['field_sha']==ref['field_sha'] and r['face_visits']==ref['face_visits'] and r['phase_calls']==ref['phase_calls']
  out[mode+'_'+tag]={k:dict(CPU_s=rows[k],wall_s=wall[k],CPU_median=statistics.median(rows[k]),CPU_ratio=statistics.median(rows[k])/statistics.median(rows['fine']),face_visits=D['cases'][mode+'_'+tag+'_'+k]['face_visits'],phase_calls=D['cases'][mode+'_'+tag+'_'+k]['phase_calls'])for k in rows}
  print('BENCH',mode,tag,out[mode+'_'+tag],flush=True)
Path('benchmark.json').write_text(json.dumps(dict(model_sha=hashlib.sha256(Path('model.py').read_bytes()).hexdigest(),results_sha=hashlib.sha256(Path('results.json').read_bytes()).hexdigest(),repeats=3,measured=out),indent=2,sort_keys=True)+'\n')
