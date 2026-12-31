#!/usr/bin/env python3
"""Separate calibrated actual 433% tier-transition pairs, no mixing with 799% primary."""
from pathlib import Path as P
import sys,json,gzip,hashlib
from reduce import select_trace,metrics
w,out=map(P,sys.argv[1:]);d=json.loads((w/'results.json').read_text());runs=[];oracles=[]
assert d['complete']
for r in d['results']:
 if r['scenario']=='oracle':oracles.append(r);continue
 raw=(w/r['tracePath']).read_bytes();trace=select_trace(json.loads(gzip.decompress(raw)));met=metrics(r,trace)
 runs.append({**r,'traceSha256':hashlib.sha256(raw).hexdigest(),'traceRawCompressedBytes':len(raw),'trace':trace,'metrics':met})
assert len(runs)==6 and len(oracles)==1
for mode in ('control','candidate'):
 a=[r for r in runs if r['mode']==mode];assert len(a)==3
 b=gzip.compress(json.dumps(a,separators=(',',':'),ensure_ascii=False).encode(),mtime=0);assert len(b)<900000;(out/f'tier-{mode}.json.gz').write_bytes(b)
(out/'tier-summary.json').write_text(json.dumps({'scope':'separate actual 433% tier transition','complete':True,'checks':d['checks'],'requests':d['requests'],'denied':d['denied'],'oracles':oracles,'summary':[{'mode':r['mode'],'width':r['width'],'scenario':r['scenario'],'rep':r['rep'],'metrics':r['metrics']}for r in runs]},ensure_ascii=False,indent=2)+'\n')
