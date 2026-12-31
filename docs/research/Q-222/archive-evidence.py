#!/usr/bin/env python3
from pathlib import Path as P
import sys,json,gzip,hashlib
from integrate import H,q210,sha,pack,read,tree
w=P(sys.argv[1]);out=P(sys.argv[2]);assembly=read(w/'assembly.json')
def evidence(store):
 p,ds,_=q210.validate_store(store);ed=[]
 for i,d in zip(p['retained'],ds):
  b=store/'releases'/i/'data/snapshots';r,a,rr=q210.rows_of(store,i)
  ed.append({'id':i,'descriptor':d,'snapshotManifestSha256':sha((b/'manifest.json').read_bytes()),'rollupManifestSha256':sha((b/'rollups/manifest.json').read_bytes()),'records':[[k,r[k]['utcMs'],sha(pack(r[k])),sha(pack(rr[k])),k in a]for k in sorted(r)]})
 return {'pointer':p,'editions':ed,'shellSha256':sha((store/'switcher.mjs').read_bytes())}
proof={'assembly':assembly,'producer':[read(w/n/'proof.json')for n in ('cold','warm','day3','day4')],'legacySmoke':{n:read(w/(n+'-legacy-smoke.json'))for n in ('baseline','adaptive')},'stageEvidence':{n:evidence(w/n/'preview/lm09-full')for n in ('baseline','adaptive')}}
proof['stageEvidence']['later']=evidence(w/'later');b=gzip.compress(pack(proof),mtime=0);(out/'release-evidence.json.gz').write_bytes(b);print('release evidence bytes',len(b))
