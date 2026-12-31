#!/usr/bin/env python3
from pathlib import Path as P
import json,gzip,sys,shutil
from patch import H,q210,read,sha,pack
w=P(sys.argv[1]);source=P(sys.argv[2])
def record(store,d,id):
 rows,days,rollups=q210.rows_of(store,id)
 return {'records':len(rows),'days':len(days),'recordDigest':sha(pack([[k,rows[k]['utcMs'],sha(pack(rows[k])),sha(pack(rollups[k])),k in days]for k in sorted(rows)])),'manifestSha256':d['manifestSha256']}
stages={}
for name,store in [('source',source/'candidate'),('source4',source/'gen4'),('baseline',w/'baseline'),('candidate',w/'candidate'),('gen4',w/'gen4')]:
 p,ds,_=q210.validate_store(store)
 stages[name]={'pointer':p,'editions':[{'id':i,'descriptor':d,'record':record(store,d,i)}for i,d in zip(p['retained'],ds)]}
raw={'stages':stages}
(w/'assembly.json').write_text(json.dumps(raw,indent=2)+'\n')
for a,b in [('assembly.json','assembly.json.gz'),('motion.json','motion.json.gz'),('resources.json','resources.json.gz'),('grace.json','grace.json.gz')]:
 data=gzip.compress((w/a).read_bytes(),mtime=0);assert len(data)<900000;(H/b).write_bytes(data)
for name in ['unit.json','settle-guard.json']:shutil.copyfile(w/name,H/name)
