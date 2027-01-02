"""Restore actual stored Q282 states into native model. No guard is bypassed."""
from pathlib import Path
import model as x
import numpy as np,json,math,sys
P=x.P
_,_,rec,micro,scope,hashes=x.e.chain();out=[];N=0;modelSHA=x.sha(P/'model.py');existing=P/'restart-verification.json';reuse={}
if '--reuse' in sys.argv and existing.exists():
 old=json.loads(existing.read_text());assert old['modelSHA']==modelSHA; reuse={a['case']:a for a in old['cases']}
for p in sorted(P.glob('*.json')):
 if p.name in ('verification.json','summary.json','restart-verification.json'):continue
 r=json.loads(p.read_text());f=P/r['file'];assert x.sha(f)==r['sha'];N0=N
 if r['name'] in reuse and reuse[r['name']]['sha']==r['sha']:
  out.append(reuse[r['name']]);N+=reuse[r['name']]['caseChecks'];continue
 z=np.load(f);tau=math.inf if r['tau_s']=='none' else r['tau_s'];_,_,_,w,domains,states,sources=x.opening(r['index'],r['f'],r['source']);assert np.array_equal(w,z['weights']);n=len(z['t']);j=n//2
 def restore(i):return [[z[k+str(f)][i].copy()for k in x.KEYS]for f in range(len(w))]
 st=restore(j-1);new,meta,toa,pack,mass,donors,res=x.step(st,domains,sources,w,rec[j],micro[j],tau);maxerr=0.;bitwise=0
 for i,ns in enumerate(new):
  for k,a in zip(x.KEYS,ns):
   b=z[k+str(i)][j];ee=float(np.max(abs(a-b)))if a.size else 0.;maxerr=max(maxerr,ee);assert ee<2e-6,(r['name'],k,ee);bitwise+=int(np.array_equal(a,b));N+=1
 for a,b in [(toa,z['toa'][j]),(pack,z['mixPacket'][j]),(mass,z['mixMass'][j]),(donors,z['donorMass'][j])]:
  ee=float(np.max(abs(np.asarray(a)-np.asarray(b))));maxerr=max(maxerr,ee);assert ee<2e-6,(r['name'],ee);N+=1
 rejected=None
 if r['failure'] is not None:
  old=restore(n-1);st=[[a.copy()for a in s]for s in old]
  try:x.step(st,domains,sources,w,rec[n],micro[n],tau)
  except (ValueError,ArithmeticError,RuntimeError) as err:
   assert str(err)==r['failure']['error'],(r['name'],str(err),r['failure']['error']);assert all(np.array_equal(a,b) for u,v in zip(st,old)for a,b in zip(u,v));rejected=str(err);N+=1
  else:raise AssertionError('rejected guard accepted during exact restart')
 print(r['name'],j,maxerr,bitwise,rejected,flush=True);out.append(dict(case=r['name'],file=r['file'],sha=r['sha'],step=j,maxError=maxerr,bitwiseArrays=bitwise,arrays=5*len(w),atomicRejectedRestart=rejected,caseChecks=N-N0))
(P/'restart-verification.json').write_text(json.dumps(dict(passed=True,cases=out,checks=N,modelSHA=modelSHA),indent=2,allow_nan=False)+'\n')
