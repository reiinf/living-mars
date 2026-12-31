"""Verify live report against actual Q184 fixture/policy archives and harness controls."""
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).resolve().parent;D=P.parent;L=json.load(open(P/'live-browser.json'));m=json.load(open(D/'Q-184/manifest.json'))
assert L['complete'] and L['visibility']=='visible' and len(L['probes'])==9
for name,mode,t,n in L['stages']:
 c=next(x for x in m['cases']if x['name']==name);r=next(x for x in c['refs']if x['method']=='q178'and x['mode']==mode)
 assert r['counts']['exact']==n
assert L['tests']==['invalid rejected','abort no stale result','restart correct']
out={}
for label in ('worker','main','idle'):
 r=[x for x in L['probes']if x[0]==label];assert len(r)==3 and all(x[13]==(0 if label=='idle'else 32)for x in r)
 out[label]=dict(windows=len(r),frames=sum(x[2]for x in r),maxFrameGap=max(x[5]for x in r),over32=sum(x[6]for x in r),over50=sum(x[7]for x in r),longTasks=sum(x[8]for x in r),maxTimerDelay=max(x[12]for x in r),rounds=sum(x[13]for x in r))
files=['browser-test.html','browser-test.mjs','browser-worker.mjs','worker-core.mjs','client.mjs','selector.mjs','check.mjs','manifest.json']
S={f:hashlib.sha256((D/'Q-184'/f).read_bytes()).hexdigest()for f in files}
# Browser harness verifies raw and compressed fixture SHA, not source hashes;
# these are local immutable sources for reproducing observed page.
(P/'browser-audit.json').write_text(json.dumps(dict(status='pass',scope='actual visible remotely hosted report; locally checked policy fallback counts and harness controls; not browser source byte attestation',summary=out,sourceSHA=S,limits=['same 32 runs worker/main each three windows, idle matched worker duration; main yields between stages','main and worker parity checks have slightly different helper implementation','no Mie computation in any run','one visible cloud Chrome environment, not physical phone','main JS heap API not worker RSS','script scope literal says local but live URL observed public Pages']),indent=2)+'\n')
print(out)
