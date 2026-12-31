#!/usr/bin/env python3
from pathlib import Path as P
import sys,json,gzip
from patch import H,q210,read,sha,pack
w=P(sys.argv[1]);source=P(sys.argv[2]);late=P(sys.argv[3]);stages={}
for name,store in [('source',source),('source4',late)]+[(n,w/n)for n in ('oracle','control','candidate','worker-plain','gen4','safe-plain')]:
 p,ds,_=q210.validate_store(store);ed=[]
 for id,d in zip(p['retained'],ds):
  rows,days,rollups=q210.rows_of(store,id)
  record={'records':len(rows),'days':len(days),'recordDigest':sha(pack([[k,rows[k]['utcMs'],sha(pack(rows[k])),sha(pack(rollups[k])),k in days]for k in sorted(rows)])),'manifestSha256':d['manifestSha256']}
  ed.append({'id':id,'descriptor':d,'record':record})
 stages[name]={'pointer':p,'editions':ed}
b=gzip.compress(json.dumps(stages,ensure_ascii=False,separators=(',',':')).encode(),mtime=0);assert len(b)<900000;(H/'stage-proof.json.gz').write_bytes(b)
