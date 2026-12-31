#!/usr/bin/env python3
import json,gzip,hashlib,sys
from pathlib import Path
src=Path(sys.argv[1]);out=Path(sys.argv[2]);d=json.loads(src.read_text());assert d['complete']
summary={k:d[k] for k in ('checks','chrome','denied','errors','exterior','complete')};summary['files']=[];summary['metrics']=[]
for width in (1440,390,320):
 runs=[r for r in d['runs'] if r['width']==width];assert len(runs)==3
 b=gzip.compress((json.dumps(runs,sort_keys=True,ensure_ascii=False,separators=(',',':'))+'\n').encode(),mtime=0);name=f'browser-{width}.json.gz';(out/name).write_bytes(b);summary['files'].append(dict(name=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
 for r in runs:
  rows=[]
  for o in r['observed']:
   m={'zoom':o['settled']['zoom'],'settled':[o['settled']['width'],o['settled']['height']],'sha':o['settled']['sha']}
   for k in ('spin','drag'):
    x=o[k];m[k]={i:x[i] for i in ('gaps','draws','geometry','raster','ui','blit','edge','previewRows','badgeRows','reducedRows','taskCpuDelta','scriptCpuDelta','heap','additionalBytes','additionalRequests','settledDims','moves')}
   rows.append(m)
  summary['metrics'].append({'width':width,'mode':r['mode'],'rows':rows,'network':{'requests':r['network']['requests'],'bytes':r['network']['bytes']},'overlays':[{'sha':s['sha'],'meta':s['meta']} for s in r['overlays']]})
(out/'browser-summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
