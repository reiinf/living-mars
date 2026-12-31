#!/usr/bin/env python3
"""Independent exact artifact, raw CDP trace, generation and bounded memory QA."""
from pathlib import Path as P
import json,gzip,hashlib,sys,math,statistics,collections
H=P(__file__).resolve().parent;checks=0
def must(x,label):
 global checks;checks+=1
 if not x:raise AssertionError(label)
def sha(b):return hashlib.sha256(b).hexdigest()
def pack(x):return (json.dumps(x,ensure_ascii=False,separators=(',',':'),sort_keys=True)+'\n').encode()
def read(p):return json.loads(p.read_bytes())
def gz(p):return json.loads(gzip.decompress(p.read_bytes()))
def close(x,y,tol=1e-6):return abs(x-y)<=tol
def union(xs,a,b):
 events=[]
 for u,v in xs:
  u=max(a,u);v=min(b,v)
  if u<v:events.extend([(u,1),(v,-1)])
 active=0;last=0;total=0
 for t,delta in sorted(events):
  if active:total+=t-last
  active+=delta;last=t
 return total
def gaps(a,b,ts):
 ar=[a,*sorted(set(t for t in ts if a<=t<=b)),b]
 return [v-u for u,v in zip(ar,ar[1:])]
def stat(x):
 x=sorted(x);return {'count':len(x),'p50':x[len(x)//2]if x else None,'p95':x[max(0,math.ceil(.95*len(x))-1)]if x else None,'max':x[-1]if x else None}
proof=gz(H/'stage-proof.json.gz');must(set(proof)=={'source','source4','control','worker','worker-plain','gen4'},'actual six staged stores')
old=gz(H.parent/'Q-240/stage-proof.json.gz')['fix-plain']['editions'];old={e['record']['manifestSha256']:e for e in old}
q228=gz(H.parent/'Q-228/assembly.json.gz');records={e['record']['manifestSha256']:e['record']for e in q228['reports']}
source={e['record']['manifestSha256']:e['descriptor']for n in ('source','source4')for e in proof[n]['editions']}
for n,p in proof.items():
 must(p['pointer']['active']==p['editions'][0]['id']and p['pointer']['previous']==p['editions'][1]['id'],'immutable pointer')
 for e in p['editions']:
  d=e['descriptor'];m=d['manifestSha256'];must(sha(pack(d))==e['id'],'descriptor content address');must(e['record']==records[m],'exact Q228/Q240 frame and rollup rows')
  b=source[m];must(all(d[k]==b[k]for k in ('identity','coverage','sharedAssets','sharedChunks','manifestSha256')),'same physical records and immutable maps')
  must(sha(pack(d['sharedAssets']['files']))==d['sharedAssets']['bundle'],'exact shared asset bundle')
  if m in old:
   must(d['sharedAssets']==old[m]['descriptor']['sharedAssets'],'exact Q240 asset inventory')
   if n in ('source','source4'):must(d['files']==old[m]['descriptor']['files'],'exact Q240 source code and rows')
  if n not in ('source','source4'):
   changes={k for k in d['files']if k in b['files']and d['files'][k]!=b['files'][k]};added=set(d['files'])-set(b['files'])
   baseChanges={'src/globe.js','src/app.js','src/playback.mjs','src/rollup-reader.mjs','src/detail-lod.js','src/detail-worker.js'}
   if n=='control':must(changes==baseChanges and not added,'control timing only')
   else:
    must(added=={'src/preview-controller.js','src/preview-raster.js'},'only new presentation worker modules')
    must(changes==(baseChanges|{'module-allowlist.json'} if n=='worker'else {'src/globe.js','module-allowlist.json'}),'only worker/timing presentation files')
    for f in ('patch.py','worker-controller.js'):must(d['researchSourceSha256']['Q-246/'+f]==sha((H/f).read_bytes()),'actual worker source pin')
   must(set(b['files'])<=set(d['files']),'no source file removal')
  # User explicitly leaves original JPEG unchanged. Exact shared asset hash.
  must(d['sharedAssets']['files']['mars-viking.jpg']==b['sharedAssets']['files']['mars-viking.jpg'],'base JPEG untouched')
  for k in d['files']:must(not any(x in k.split('/')for x in ('world.js','checkpoint-cache.js','water-replay.js','hydrology.js','checkpoints')),'client solver absent')
must(proof['worker-plain']['pointer']['previous'] not in proof['gen4']['pointer']['retained'],'first old worker shell retired')
must(proof['worker-plain']['pointer']['active'] in proof['gen4']['pointer']['retained'],'same warm worker shell retained')
u=read(H/'unit.json');must(u['status']=='PASS' and u['checks']==577 and u['frames']==35 and u['pixels']==5419400,'exact original Q240 full worker pixels + controller stale/cap/timeout')
must(u['memory']['tileBytes']==8*1536**2 and u['memory']['geometryBytes']<=600**2*32,'unit worker memory caps')
s=read(H/'summary.json');must(s['complete']and s['denied']==0 and len(s['summary'])==54 and len(s['oracles'])==3,'54 traced calibration scenarios + 3 actual oracles')
oracles={r['width']:r['exact']for r in s['oracles']}
for w in (390,320,1440):
 prev=gz(H.parent/'Q-240'/f'trace-fix-{w}.json.gz');must(oracles[w]==prev[0]['exact'],'exact Q240 archived oracle')
seen=set();runs=[];workerRuns=0
for mode in ('control','worker'):
 for w in (390,320,1440):
  a=gz(H/f'trace-{mode}-{w}.json.gz');must(len(a)==9,'nine runs each width/variant')
  for r in a:
   key=(r['mode'],r['width'],r['scenario'],r['rep']);must(key not in seen and key[0]==mode and key[1]==w,'unique traced case');seen.add(key);runs.append(r)
   must(r['exact']==oracles[w]and r['exact']['coverage']==1 and r['exact']['mode']=='settled','full exact settled RGBA')
   must(r['natural']['coverage']==1 and r['natural']['status']=='ready','natural full detail restored')
   must(len(r['moves'])==42 and all(y>=x for x,y in zip(r['moves'],r['moves'][1:])),'same actual fixed pan trajectory')
   o=r['observations'];t=r['trace'];m=r['metrics'];must(len(r['traceSha256'])==64 and r['traceRawCompressedBytes']>0,'raw local trace digest')
   marks={x['name']:x['start']for x in o['marks']};tm={x[0]:x[1]for x in t['marks']};t0=marks['q240:pan-start']
   for k in ('q240:pan-start','q240:pan-end','q240:detail-restored'):must(close(tm[k],marks[k]-t0,.25),'page/trace clock calibration')
   downs=[x for x in o['input']if x['type']=='pointerdown'];ups=[x for x in o['input']if x['type']in ('pointerup','pointercancel')];inp=[x for x in o['input']if x['type']=='pointermove'and downs[0]['t']<=x['t']<=ups[-1]['t']]
   must(len(inp)==42 and len(ups)==1,'actual real pointer events')
   lo=inp[0]['t']-t0;hi=ups[-1]['t']-t0;must(m['active']==[lo,hi],'actual input-active interval')
   fs=[x for x in o['frames']if lo<=x['t']-t0<=hi];raf=[x['t']-t0 for x in fs];rg=[v-u for u,v in zip(raf,raf[1:])]
   bt=sorted(set(x[0]for x in t['begins']if lo<=x[0]<=hi));period=statistics.median([v-u for u,v in zip(bt,bt[1:])]);must(close(m['beginFramePeriodMs'],period)and 15<period<18,'actual BeginFrame period')
   must(m['rafMissedSlots']==sum(max(0,round(v/period)-1)for v in rg),'independent rAF missed slots')
   must(close(m['output']['gaps']['max'],max(gaps(lo,hi,t['outputs'])))and m['output']['count']>5,'software output stall')
   observed=[x for i,x in enumerate(fs)if i and x['serial']!=fs[i-1]['serial']];dr=[x['t']-t0 for x in observed];must(close(m['mapObserved']['gaps']['max'],max(gaps(lo,hi,dr))),'new visible map serial gaps')
   must(close(m['restoredMsFromUp'],o['restored']-ups[-1]['t']) and m['restoredMsFromUp']>=150,'full ready restore timing')
   full=[x['now']-t0 for x in o['frames']if x['now']-t0>=hi and x['quality']=='settled'and x['coverage']>=.999 and x['status']=='ready'];must(full and close(m['firstReadySampleMsFromUp'],min(full)-hi),'first observed ready rAF')
   groups={
    'globe':[x[1:3]for x in t['spans']if x[0]=='q240:globe-total'],
    'geometry':[x[1:3]for x in t['spans']if x[0]=='q240:globe-geometry'],
    'rasterJS':[x[1:3]for x in t['spans']if x[0]=='q240:globe-raster'],
    'workerCommit':[x[1:3]for x in t['spans']if x[0]=='q246:worker-commit'],
    'mirrorCopy':[x[1:3]for x in t['spans']if x[0]=='q246:asset-copy'],
    'previewWorkerGeometry':[x[1:3]for x in t['spans']if x[0]=='q246:worker-geometry'],
    'previewWorkerRaster':[x[1:3]for x in t['spans']if x[0]=='q246:worker-raster'],
    'state':[x[1:3]for x in t['spans']if x[0]=='q240:render-state'],
    'charts':[x[1:3]for x in t['spans']if x[0]in ('q240:surface-chart','q240:interval-chart','q240:comparison-chart')],
    'snapshotVerify':[x[1:3]for x in t['spans']if x[0]in ('q240:snapshot-verify-js','q240:snapshot-overlap')],
    'rollupVerify':[x[1:3]for x in t['spans']if x[0]=='q240:rollup-verify-js'],
    'GC':[x[1:3]for x in t['native']if x[0]in ('MinorGC','MajorGC')and x[4]=='CrRendererMain'],
    'vizDraw':[x[1:3]for x in t['native']if x[0]=='Display::DrawAndSwap']
   }
   for k,v in groups.items():
    must(close(m['spans'][k]['unionMs'],union(v,lo,hi)),'independent trace union '+k)
    must(close(m['restoreSpans'][k],union(v,hi,o['restored']-t0)),'restoration phase overlap '+k)
   must(close(m['mainRenderWorkMs'],union(groups['globe']+groups['workerCommit']+groups['mirrorCopy'],lo,hi)),'main rendering union excludes worker')
   reporter=collections.defaultdict(list)
   for x in t['pipeline']:
    if lo<=x[0]<=hi and x[3]is not None:reporter[tuple(x[1:4])].append(x)
   rs=collections.Counter()
   for xs in reporter.values():
    status={x[4]for x in xs}
    if status&{'STATE_PRESENTED_ALL','STATE_PRESENTED_PARTIAL'}:rs['presented']+=1
    elif 'STATE_DROPPED'in status and any(x[5]for x in xs):rs['droppedAffectsSmoothness']+=1
    elif 'STATE_NO_UPDATE_DESIRED'in status:rs['noUpdateDesired']+=1
    else:rs['other']+=1
   must(m['reporter']==dict(rs),'unique pipeline frame/source/tree no fork doublecount')
   for z in (r['initial'],r['after']):
    g=z['globe'];must(g['coarse']['cached']<=8 and g['fine']['cached']<=16 and g['decode']['peak']<=2,'original resource caps')
    for n in ('globeCompressed','atlasCompressed','contextCompressed'):
     v=z[n];must(v['bytes']<=v['limit']['bytes']and v['peakBytes']<=v['limit']['bytes']and v['rejected']==0,'verified compressed cap')
   if mode=='worker':
    workerRuns+=1;must(m['workerDelta']['submitted']>0 and m['workerDelta']['painted']>0,'actual completed worker previews')
    must(m['workerDelta']['submitted']>=m['workerDelta']['painted'] and m['workerMirrorPeakBytes']<=8*1536**2,'one active bounded mirror')
    must(m['workerExtraPeakBytes']<=2*(4147200+8*1536**2)+600**2*32+2*600**2*4+513**2*5*4,'conservative explicit worker peak')
    must(m['workerExtraConservativePeakBytes']<=m['workerExtraPeakBytes']+8*1536**2,'bounded possible retained mirror refs')
    must(any(x[0]=='q246:worker-raster'and 'Worker'in x[3]for x in t['spans'])and any(x[0]=='q246:worker-commit'and x[3]=='CrRendererMain'for x in t['spans']),'actual off-main compute + main commit')
    must(m['workerObservedFrames']==sum(x.get('renderer')=='worker'for x in observed),'actual worker visible frames')
    for x in observed:
     if x.get('renderer')=='worker':
      must(x['quality']=='interactive' and x['width']<=600 and x['height']<=600,'worker only bounded preview, no settled worker')
      must(max(x['width'],x['height'])<=x['previewOriginal']and max(x['width'],x['height'])>=min(x['previewOriginal'],280),'unchanged preview resolution bounds')
   else:must(m['workerDelta']['painted']==0 and not groups['previewWorkerRaster'],'control original Q240')
   # Independently validate any observed old-frame sample was painted BEFORE new
   # app state render. Previously completed image may wait, stale new commit may not.
   for x in observed:
    if x.get('solarInstant')and x.get('staticFrame')and x['solarInstant']!=x['staticFrame']:
     kind='q246:worker-commit'if x.get('renderer')=='worker'else'q240:globe-total'
     pe=max((v['start']+v['duration']for v in o['measures']if v['name']==kind and v['start']+v['duration']<=x['now']+.2),default=None)
     se=max((v['start']+v['duration']for v in o['measures']if v['name']=='q240:render-state'and v['start']+v['duration']<=x['now']+.2),default=None)
     must(pe is not None and se is not None and pe<se,'old previous image waiting, not stale paint')
   must(m['staleCommitCount']==0 and m['instantParity'],'no observed stale commits')
   if r['scenario']=='steady':must(m['tileHTTP']==m['decodeDelta']==m['packageChunkHTTP']==0,'warm steady calibrated')
   elif r['scenario']=='cold':must(m['tileHTTP']==2 and m['decodeDelta']==2 and m['workerCoarseDelta']==m['workerFineDelta']==1,'real cold seam two decoded tiles')
   else:
    must(m['tileHTTP']==m['decodeDelta']==0 and m['packageChunkHTTP']>=5,'actual package prep while warm')
    must(m['spans']['snapshotVerify']['unionMs']+m['spans']['rollupVerify']['unionMs']>0 and m['spans']['state']['unionMs']>0,'actual package and chart render')
    must(marks['q240:pan-start']<marks['q240:release-package']<marks['q240:chart-input']<marks['q240:pan-end'],'actual gate during pan')
    must(r['swap']['afterSwap']==r['exact'],'old lease rejected, successful exact retry')
   q=next(x for x in s['summary']if (x['mode'],x['width'],x['scenario'],x['rep'])==key);must(q['metrics']==m,'summary exact raw metrics')
must(len(seen)==54 and workerRuns==27,'all worker and control scenarios')
g=read(H/'guards.json');must(g['complete']and g['denied']==0 and len(g['guards'])==4 and len(g['layers'])==6,'actual fallback/retention/park/layer suite')
for v in g['guards']:
 must(v['parked']['globe']['parked'] and v['parked']['globe']['geometryBytes']==0 and v['parked']['globe']['canvasBytes']==4,'actual offscreen release')
 must(not v['parked']['globe']['previewWorker']['worker']and v['parked']['globe']['previewWorker']['extraBytes']==0,'worker release with park')
 must(v['exact']==v['returned']==oracles[v['width']],'exact parked return and source parity')
 if v['failWorker']:must(v['blocked']and v['after']['globe']['previewWorker']['painted']==0 and v['after']['globe']['previewWorker']['terminated']>0,'actual 503 worker fallback')
 else:must(v['retainedWorkerPath']and v['after']['globe']['previewWorker']['painted']>0,'actual cold worker latest retained path')
for w in (390,320,1440):
 a,b=[r for r in g['layers']if r['width']==w];must(a['views']==b['views']and [x['layer']for x in a['views']]==['world','elevation','thermal','environment'],'four actual exact settled layers')
st=g['stale'];must(st['reply'] and st['id'] not in st['paintIds']and st['worker']['discarded']>st['before']['discarded'],'actual old-time delayed worker response rejected, not painted')
must(st['solar']==st['expected']['solar']and st['utc']==st['expected']['utc'],'exact day4 stored clock record')
tr=g['transport'];must(len(tr['results'])==2 and tr['results'][1]['scarA']>0,'actual worker transport including scar')
for v in tr['results']:must(v['diffs']==0 and v['shaA']==v['shaB']and v['coarseA']==v['coarseB']and v['fineA']==v['fineB']and v['scarA']==v['scarB'],'actual raw raster transport parity')
if len(sys.argv)>1:
 sys.path.insert(0,str(H));from patch import q210
 w=P(sys.argv[1]);sourceDir=P(sys.argv[2]);late=P(sys.argv[3])
 for n,p in proof.items():
  store=sourceDir if n=='source'else late if n=='source4'else w/n;ptr,ds,_=q210.validate_store(store);must(ptr==p['pointer'],'actual pointer')
  for e,d in zip(p['editions'],ds):
   must(d==e['descriptor'],'actual stage file inventory');rows,days,rollups=q210.rows_of(store,e['id'])
   must(sha(pack([[k,rows[k]['utcMs'],sha(pack(rows[k])),sha(pack(rollups[k])),k in days]for k in sorted(rows)]))==e['record']['recordDigest'],'actual all rows/rollups')
print(json.dumps({'status':'PASS','checks':checks,'tracedBrowserChecks':s['checks'],'guardBrowserChecks':g['checks'],'unitChecks':u['checks'],'actualFullStage':len(sys.argv)>1},ensure_ascii=False))
