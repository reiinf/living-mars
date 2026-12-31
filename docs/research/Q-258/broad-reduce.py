#!/usr/bin/env python3
"""Archive every completed 390 broad-plan case plus interrupted 320 summaries."""
from pathlib import Path as P
import sys,json,gzip,hashlib
from reduce import select_trace,metrics
w,out=map(P,sys.argv[1:]);d=json.loads((w/'results.json').read_text());runs=[];partial=[]
for r in d['results']:
 if r['scenario']=='oracle':continue
 raw=(w/r['tracePath']).read_bytes();trace=select_trace(json.loads(gzip.decompress(raw)));met=metrics(r,trace)
 x={**r,'traceSha256':hashlib.sha256(raw).hexdigest(),'traceRawCompressedBytes':len(raw),'trace':trace,'metrics':met}
 if r['width']==390:runs.append(x)
 else:partial.append({'mode':r['mode'],'width':r['width'],'scenario':r['scenario'],'rep':r['rep'],'metrics':met,'traceSha256':x['traceSha256']})
assert len(runs)==18
for mode in ('control','candidate'):
 a=[r for r in runs if r['mode']==mode];assert len(a)==9
 b=gzip.compress(json.dumps(a,separators=(',',':'),ensure_ascii=False).encode(),mtime=0);assert len(b)<900000;(out/f'broad-{mode}-390.json.gz').write_bytes(b)
(out/'broad-summary.json').write_text(json.dumps({'scope':'all 18 completed 390 cases','interruptedPartial':partial,'summary':[{'mode':r['mode'],'width':r['width'],'scenario':r['scenario'],'rep':r['rep'],'metrics':r['metrics']}for r in runs]},ensure_ascii=False,indent=2)+'\n')
