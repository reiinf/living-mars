#!/usr/bin/env python3
"""Independent archive and exact data parity checks (browser measurements already recorded)."""
from pathlib import Path
import json,gzip,hashlib,math
here=Path(__file__).parent
p=json.loads((here/'browser-summary.json').read_text());checks=0
def eq(a,b):
 global checks;assert a==b,(a,b);checks+=1
def ck(v):
 global checks;assert v;checks+=1
def stat(a):
 b=sorted(a);return dict(count=len(b),max=b[-1] if b else None,p50=b[len(b)//2] if b else None,p95=b[max(0,math.ceil(len(b)*.95)-1)] if b else None)
for path,sha in json.loads((here/'source-pin.json').read_text()).items():eq(hashlib.sha256((here.parents[2]/path).read_bytes()).hexdigest(),sha)
eq(p['chrome'],'151.0.7922.34');eq(p['complete'],True);eq(p['denied'],[]);eq(p['errors'],[]);eq(p['exterior'],[]);eq(len(p['files']),3);eq(len(p['metrics']),9)
for i in ('sampling','geometry'):
 d=json.loads((here/(i+'.json')).read_text());eq(d['status'],'PASS');ck(d['checks']>1000)
for fi in p['files']:
 f=here/fi['name'];b=f.read_bytes();eq(len(b),fi['bytes']);eq(hashlib.sha256(b).hexdigest(),fi['sha256']);ck(len(b)<800000)
 rows=json.loads(gzip.decompress(b));m={x['mode']:x for x in rows};eq(set(m),{'base','exact','adaptive'});width=rows[0]['width'];eq({x['width'] for x in rows},{width})
 for mode,r in m.items():
  eq(len(r['observed']),3);eq(len(r['overlays']),4);eq([x['presses'] for x in r['observed']],[0,5,17]);eq([x['settled']['zoom'] for x in r['observed']],['100%','184%','799%']);eq([s['meta']['layer'] for s in r['overlays']],['world','elevation','thermal','environment'])
  ck(all(x['meta']['impactVisible']=='true' for x in r['overlays']));ck(r['overlays'][0]['meta']['impactPixels']!='0');ck(r['overlays'][2]['meta']['thermalKernel']=='surface-v1')
  for name in ('world.js','checkpoint-cache.js','water-replay.js','hydrology-coupled.js','airclimate.js','atmosphere.js','climate.js','geology.js','species-escape.js','co2-response.js'):
   ck('src/'+name not in r['network']['unique'])
  for j,o in enumerate(r['observed']):
   eq(o['settled'],m['base']['observed'][j]['settled']);ck(not o['settled']['previewVisible']);dims=[o['settled']['width'],o['settled']['height']]
   for k in ('spin','drag'):
    t=o[k];rs=t['rows'];ck(len(rs)>0);ck(t['gaps']['count']>5);ck(t['elapsed']>=2500);eq(t['settledDims'],dims)
    for key in ('geometry','raster','ui','blit'):eq(t[key],stat([x[key] for x in rs]));eq(t['draws'],stat([x['ms'] for x in rs]));eq(t['edge'],stat([max(x['width'],x['height']) for x in rs]));eq(t['previewRows'],sum(x['quality']=='interactive' for x in rs));eq(t['badgeRows'],sum(x['preview'] for x in rs));eq(t['reducedRows'],sum(x['previewLimit']>0 and x['previewLimit']<x['previewOriginal'] and x['quality']=='interactive' for x in rs));ck(t['taskCpuDelta']>=0 and t['scriptCpuDelta']>=0)
    for x in rs:
     if x['preview']:ck(mode=='adaptive' and x['quality']=='interactive' and j>0)
     if mode=='adaptive' and x['quality']=='interactive' and j>0:ck(max(x['width'],x['height'])>=min(x['previewOriginal'],280));ck(max(x['width'],x['height'])<=x['previewOriginal'])
  eq(r['overlays'],m['base']['overlays'])
print(json.dumps({'status':'PASS','checks':checks,'browserChecks':p['checks'],'IXUnchanged':True}));
