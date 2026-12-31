#!/usr/bin/env python3
"""Archive lightweight immutable proof; no site/asset binaries."""
from pathlib import Path as P
import sys,json,gzip,hashlib
from patch import q210,H,pack,sha
w=P(sys.argv[1]);out=P(sys.argv[2]) if len(sys.argv)>2 else H
pair=json.loads((w/'pair.json').read_bytes());later=json.loads((w/'later.json').read_bytes())
def evidence(store):
 p,ds,_=q210.validate_store(store);ed=[]
 for i,d in zip(p['retained'],ds):
  b=store/'releases'/i/'data/snapshots';r,a,rr=q210.rows_of(store,i)
  ed.append({'id':i,'descriptor':d,'snapshotManifestSha256':sha((b/'manifest.json').read_bytes()),'rollupManifestSha256':sha((b/'rollups/manifest.json').read_bytes()),'records':[[k,r[k]['utcMs'],sha(pack(r[k])),sha(pack(rr[k])),k in a] for k in sorted(r)]})
 return {'pointer':p,'editions':ed,'shellSha256':sha((store/'switcher.mjs').read_bytes())}
proof={'pair':pair,'later':later,'producer':[json.loads((w/n/'proof.json').read_bytes()) for n in ('cold','warm','day3','day4')],
       'legacySmoke':{n:json.loads((w/(n+'-legacy-smoke.json')).read_bytes()) for n in ('dual','single')},
       'stageEvidence':{n:evidence(w/n/'preview/lm09-full') for n in ('dual','single')}}
proof['stageEvidence']['later']=evidence(w/'later')
(out/'release-evidence.json.gz').write_bytes(gzip.compress(pack(proof),mtime=0))
print('evidence bytes', (out/'release-evidence.json.gz').stat().st_size)
