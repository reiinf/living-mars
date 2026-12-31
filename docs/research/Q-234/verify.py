#!/usr/bin/env python3
"""Independent compact proof; optional full immutable stage re-read."""
from pathlib import Path as P
import gzip,hashlib,json,sys,ast,math,statistics
H=P(__file__).resolve().parent;checks=0
def must(x,label):
 global checks;checks+=1
 if not x:raise AssertionError(label)
def sha(b):return hashlib.sha256(b).hexdigest()
def pack(x):return (json.dumps(x,ensure_ascii=False,separators=(',',':'),sort_keys=True)+'\n').encode()
def read(p):return json.loads(p.read_bytes())
def gz(p):return json.loads(gzip.decompress(p.read_bytes()))
def stat(a):
 b=sorted(a);return dict(count=len(b),max=b[-1]if b else None,p50=b[len(b)//2]if b else None,p95=b[max(0,math.ceil(len(b)*.95)-1)]if b else None)
old=gz(H.parent/'Q-228/assembly.json.gz');oldRecords={x['record']['manifestSha256']:x['record'] for x in old['reports']};stages=gz(H/'assembly.json.gz')['stages'];source={e['record']['manifestSha256']:e['descriptor'] for n in ('source','source4') for e in stages[n]['editions']}
must(set(stages)=={'source','source4','baseline','candidate','gen4'},'exact stages')
for a in old['stages']:
 if a['mode']!='candidate' or a['generation']>4:continue
 d=a['descriptor'];b=source[d['manifestSha256']]
 must(all(d[k]==b[k]for k in ('coverage','identity','manifestSha256','sharedAssets','sharedChunks','files')),'unchanged Q228 published artifact code/data')

for n,s in stages.items():
 p=s['pointer'];must([e['id']for e in s['editions']]==p['retained']and p['active']==p['retained'][0] and p['previous']==p['retained'][1],'retained pointer')
 for e in s['editions']:
  d=e['descriptor'];m=d['manifestSha256'];must(sha(pack(d))==e['id'],'descriptor content address');must(e['record']==oldRecords[m],'exact Q228 published record and rollup digests');must(d['schema']=='living-mars-static-edition-v1' and d['poolSchema']=='q210-shared-v1','schema')
  must(sha(pack(d['sharedAssets']['files']))==d['sharedAssets']['bundle'],'exact immutable map bundle')
  if n not in ('source','source4'):
   b=source[m];must(all(d[k]==b[k]for k in ('coverage','identity','manifestSha256','sharedAssets','sharedChunks','sourceCommit')),'exact data and assets')
   must(d['files'].keys()==b['files'].keys()and {k for k in d['files']if d['files'][k]!=b['files'][k]}=={'src/globe.js','src/detail-lod.js'},'only geometry/cache planner modules')
   must(d['researchSourceSha256']['Q-234/patch.py']==sha((H/'patch.py').read_bytes()),'source pin');must(d['researchSourceSha256']['Q-228/integrate.py']==sha((H.parent/'Q-228/integrate.py').read_bytes()),'prior integration pin')
  for k in d['files']:must(not any(x in k.split('/')for x in ('world.js','checkpoint-cache.js','water-replay.js','hydrology.js','checkpoints')),'client solver absent')
must(stages['candidate']['pointer']['previous'] not in stages['gen4']['pointer']['retained'],'first old shell retired')
must(stages['candidate']['pointer']['active'] in stages['gen4']['pointer']['retained'],'compatible old warm retained')
u=read(H/'unit.json');must(u['status']=='PASS' and u['checks']>6000000 and u['steps']==80 and u['pixels']>=6000000,'bitwise geometry')
must(u['base']['geometryAllocations']==u['candidate']['geometryAllocations'] and u['base']['imageAllocations']==u['candidate']['imageAllocations'],'no extra geometry storage');must(u['candidate']['shapeReuses']==68,'actual incremental shape reuse')
must(u['order']==['start','coarse','fine','stationary-a','stationary-b','new-motion']and u['scheduler']['peak']==2,'motion cap, coarse priority')
for v in u['timings']:
 must(v['stats']=={k:q for k,q in stat(v['samples']).items()if k in ('p50','p95')}and len(v['samples'])==40,'raw geometry profile')
def known(v):
 g=v['globe'];a=v['atlas'];c=v['context'];return sum(g[k] for k in ('baseBytes','overlayBytes','heightGridBytes','heightTextureBytes','geometryBytes','imageDataBytes','canvasBytes'))+g['coarse']['bytes']+g['fine']['bytes']+a['bytes']+a['canvasBytes']+c['baseBytes']+c['artBytes']+c['tiles']['bytes']+c['canvasBytes']+sum(v[k]['bytes'] for k in ('globeCompressed','atlasCompressed','contextCompressed'))+v['assetCatalog']['rawBytes']
def caps(z,dirty=False):
 g=z['globe'];must(g['decode']['peak']<=2 and g['coarse']['cached']<=8 and g['fine']['cached']<=16 and g['overlayBytes']==0,'bounded decoded globe')
 for h in ('globeCompressed','atlasCompressed','contextCompressed'):
  v=z[h];lim=v['limit'];must(v['bytes']<=lim['bytes'] and v['peakBytes']<=lim['bytes'] and v['peakActive']<=lim['concurrency'] and v['entries']<=lim['entries']and v['peakIncoming']<=lim['file']*lim['concurrency'] and (dirty or v['rejected']==0),'bounded verified compressed')
 must(z['atlas']['count']<=2 and z['atlas']['active']<=1 and z['context']['tiles']['cached']<=12 and z['context']['tiles']['inflight']<=2,'atlas/CTX bound')
 must(z['assetCatalog']['loads']<=1 and z['assetCatalog']['rawBytes']<=768*1024,'pinned descriptor cap')
 return known(z)
m=gz(H/'motion.json.gz');must(m['complete'] and m['denied']==0 and len(m['results'])==12,'12 real ABBA Chrome runs')
prev=gz(H.parent/'Q-228/motion-verification.json.gz');summary=[]
for w in (390,320,1440):
 runs=[x for x in m['results'] if x['width']==w];must(len(runs)==4,'four real runs per width');must([x['mode']for x in runs]==(['adaptive','baseline','baseline','adaptive']if w==320 else ['baseline','adaptive','adaptive','baseline']),'predefined ABBA order')
 old=next(x for x in prev['results'] if x['width']==w and x['mode']=='adaptive')
 for r in runs:
  must([x['settled']for x in r['motion']['observed']]==[x['settled']for x in old['motion']['observed']],'exact prior Q228 zoom pixels')
  must(r['motion']['overlays']==old['motion']['overlays'],'exact prior Q228 four layer pixels')
  if r['repeat']==1:
   must(r['maxFrames']==1 and r['unchangedCanvas'] and r['beforePixels']==r['afterPixels'] and abs(r['scrollDelta'])<=2,'one exact frame refresh');must(r['switchNetwork']['requests']==15,'data only swap');must(r['checks']>=40,'comprehensive interactions')
   if r['mode']=='adaptive':must(set(['active drag','drag race','wheel inverse race'])<=set(r['guards']),'gesture leases')
  for j,o in enumerate(r['motion']['observed']):
   must(o['presses']==[0,5,17][j]and o['settled']['zoom']==['100%','184%','799%'][j] and not o['settled']['previewVisible'],'zoom and full settled')
   for k in ('spin','drag'):
    t=o[k];rs=t['rows'];must(t['elapsed']>=2500 and len(rs)>0 and t['gaps']['count']>5,'actual timed run')
    must(t['gaps']==stat(t['gapRows']),'raw RAF gap timing');must(t['draws']==stat([x['ms']for x in rs]),'raw draw timing')
    for key in ('geometry','raster','ui','blit'):must(t[key]==stat([x[key]for x in rs]),'raw phase timing')
    must(t['settledDims']==[o['settled']['width'],o['settled']['height']],'full resolution after motion')
    if k=='drag':must(t['moves']==42,'fixed real drag path')
    for f in rs:
     if f['preview']:must(f['quality']=='interactive' and j>0,'preview label')
     if f['quality']=='interactive' and j>0:must(min(f['previewOriginal'],280)<=max(f['width'],f['height'])<=f['previewOriginal'],'no weaker adaptive quality')
    for z in (t['resourcesBefore'],t['resources']):caps(z)
    a=t['resourcesBefore']['globe']['allocation'];b=t['resources']['globe']['allocation'];must(all(b[q]>=a[q]for q in a),'allocation counters monotonic')
    if r['mode']=='baseline':must(b['shapeReuses']==0,'instrumented original')
    else:must(t['resources']['globe']['decode']['mainCoarse']==0,'worker coarse actual default')
 for j in (0,1,2):
  for k in ('spin','drag'):
   for mode in ('baseline','adaptive'):
    vals=[r['motion']['observed'][j][k]['gaps']['p95']for r in runs if r['mode']==mode]
    summary.append({'width':w,'zoom':[100,184,799][j],'motion':k,'mode':mode,'samples':vals,'medianOfTwoP95':statistics.median(vals)})
last=next(x for x in m['results'] if x['width']==1440 and x['repeat']==1 and x['mode']=='adaptive')
must(set(['offline','bad-pointer','bad-descriptor','chunk','rollup','shell','paint','omitted A/B','interaction race','rollback pointer','retired shell path','retired existing worker and shared assets'])<=set(last['guards']),'extended actual failures')
b=gz(H/'resources.json.gz');must(b['complete'] and b['denied']==0 and len(b['results'])==2,'actual resource paired, cold and dirty')
a,c=b['results'];must(a['hashes']==c['hashes'],'all exact settled 390 maps')
prior=gz(H.parent/'Q-228/browser-verification.json.gz');old=next(v for v in prior['results']if v['width']==390 and v['mode']=='candidate'and not v['stress']);must(c['hashes']==old['hashes'],'exact prior Q228 settled maps')
for r in (a,c):
 must(r['knownPeakBytes']==max(known(z) for z in r['resources']),'independent explicit memory peak')
 for z in r['resources']:must(caps(z)==z['knownBytes'],'bounded resource snapshots')
 by={z['name']:z for z in r['resources']};must(by['globe-park']['globe']['geometryBytes']==by['globe-park']['globe']['imageDataBytes']==0 and by['globe-park']['globe']['canvasBytes']==4,'globe park and release');must(by['atlas-park']['atlas']['canvasBytes']==4,'atlas park')
 must(by['low-trim']['globe']['coarse']['cached']<=2 and by['low-trim']['globe']['fine']['cached']<=2,'idle trim')
 must(all(r['assets'][k]['requests']==0 for k in ('globeRepeat','atlasRepeat','atlasRapid','contextRepeat','swapAssets')),'warm views no retransmit')
must(len(c['swaps'])==2 and all(x['utc']==c['swaps'][0]['utc']for x in c['swaps']),'exact two release swaps, retained cursor')
for k in ('coarse','fine'):
 must(c['grace']['start'][k]['evictions']==c['grace']['short'][k]['evictions'],'no premature quiet trim')
 must(c['grace']['end'][k]['cached']<=min(c['grace']['end'][k]['limit'],c['grace']['end'][k]['requested']+2),'eventual trim to bounded visible+2')
race=b['raceProof'];must(race['resources']['atlasCompressed']['rejected']==1 and race['net']['maxPerURL']==2 and race['atlas']==c['hashes']['atlases'][5],'same-length dirty tile SHA rejects, retry exact')
d=b['decoder'];must(len(d['results'])==8 and d['stats']['workerCoarse']==8 and d['stats']['mainCoarse']==0,'eight actual coarse worker decodes')
for r in d['results']:must(r['diff']==0 and r['worker']==r['reference']and r['bytes']==1536**2,'exact independently decoded grayscale')
must(d['fallback']['sha']==d['results'][0]['reference'] and d['fallback']['stats']['mainCoarse']==1,'exact no-worker fallback')
sg=read(H/'settle-guard.json');must(sg['status']=='PASS'and sg['denied']==0 and {x['width']for x in sg['runs']}=={320,390,1440},'actual cold retained worker path all widths')
for x in sg['runs']:must(x['settlingRejected']and x['sameCanvas']and x['retiredColdWorker'],'same Canvas and safe retained worker')
gr=gz(H/'grace.json.gz');must(gr['complete'] and gr['denied']==0 and len(gr['results'])==2,'actual nonvacuous warm grace pair')
g0,g1=gr['results'];must(g0['mode']=='baseline' and g1['mode']=='candidate','paired warm grace variants')
def surplus(z):
 g=z['globe'];return sum(max(0,g[k]['cached']-min(g[k]['limit'],g[k]['requested']+2)) for k in ('coarse','fine'))
for v in (g0,g1):
 must(v['surplus']==[surplus(v[k])for k in ('before','short','end')],'independent decoded warm surplus')
 must(v['surplus'][0]>0 and v['surplus'][2]==0,'nonvacuous warm stock then eventual trim')
 must(v['returnDecoded']==v['back']['globe']['decode']['finished']-v['short']['globe']['decode']['finished'],'actual decode count')
 for z in [*v['sweep'],v['before'],v['short'],v['back'],v['end']]:caps(z)
must(g0['surplus']==[9,0,0] and g1['surplus']==[9,9,0],'Q228 short trim vs Q234 grace retains nine real tiles');must(g0['returnDecoded']==2 and g1['returnDecoded']==0,'actual avoided two redundant decodes');must(g1['before']['globe']['decode']['peak']==1 and g1['before']['globe']['decode']['startedMoving']==15,'actual moving sweep one decode lane')
must(all(g1['before']['globe'][k]['evictions']==g1['short']['globe'][k]['evictions'] for k in ('coarse','fine')),'no early Q234 warm evictions')
if len(sys.argv)>1:
 sys.path.insert(0,str(H));from patch import q210
 w=P(sys.argv[1]);src=P(sys.argv[2])
 for n,s in stages.items():
  store=src/'candidate' if n=='source' else src/'gen4' if n=='source4' else w/n
  p,ds,_=q210.validate_store(store);must(p==s['pointer'],'actual pointer')
  for e,d in zip(s['editions'],ds):
   must(d==e['descriptor'],'actual exact file hashes');rows,days,rollups=q210.rows_of(store,e['id']);must(sha(pack([[k,rows[k]['utcMs'],sha(pack(rows[k])),sha(pack(rollups[k])),k in days]for k in sorted(rows)]))==e['record']['recordDigest'],'actual all rows/rollups')
print(json.dumps({'status':'PASS','checks':checks,'browserChecks':m['checks']+b['checks']+sg['checks']+gr['checks'],'unitChecks':u['checks'],'actualFullStage':len(sys.argv)>1,'motionP95':summary},ensure_ascii=False))
