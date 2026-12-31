#!/usr/bin/env python3
"""Independent raw trace/statistics and exact package/settled-pixel checks."""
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
 # Endpoint sweep, independent of reduce.py's merged intervals.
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
proof=gz(H/'stage-proof.json.gz');must(set(proof)=={'source','control','fix','fix-plain'},'four exact stages')
old=gz(H.parent/'Q-234/assembly.json.gz')['stages']['candidate']['editions'];old={e['record']['manifestSha256']:e for e in old}
source={e['record']['manifestSha256']:e['descriptor']for e in proof['source']['editions']}
for n,p in proof.items():
 must(p['pointer']['active']==p['editions'][0]['id']and p['pointer']['previous']==p['editions'][1]['id'],'actual immutable pointer')
 for e in p['editions']:
  d=e['descriptor'];m=d['manifestSha256'];must(sha(pack(d))==e['id'],'descriptor hash');must(e['record']==old[m]['record'],'exact Q234 frame+rollup digest')
  must(d['identity']==old[m]['descriptor']['identity']and d['sharedAssets']==old[m]['descriptor']['sharedAssets']and d['sharedChunks']==old[m]['descriptor']['sharedChunks'],'same physical identity/map/chunks')
  must(sha(pack(d['sharedAssets']['files']))==d['sharedAssets']['bundle'],'exact pool hash')
  if n=='source':must(d['files']==old[m]['descriptor']['files'],'exact Q234 code and records')
  else:
   changes={k for k in d['files']if d['files'][k]!=source[m]['files'][k]};must(d['files'].keys()==source[m]['files'].keys(),'same module inventory')
   must(changes==({'src/globe.js'}if n=='fix-plain' else {'src/globe.js','src/app.js','src/playback.mjs','src/rollup-reader.mjs','src/detail-lod.js','src/detail-worker.js'}),'only presentation timing/relief')
   if n!='fix-plain':must(d['researchSourceSha256']['Q-240/instrument.py']==sha((H/'instrument.py').read_bytes()),'timing source pin')
   if n.startswith('fix'):must(d['researchSourceSha256']['Q-240/candidate.py']==sha((H/'candidate.py').read_bytes()),'candidate source pin')
  for k in d['files']:must(not any(x in k.split('/')for x in ('world.js','checkpoint-cache.js','water-replay.js','hydrology.js','checkpoints')),'no client solver')
u=read(H/'unit.json');must(u['status']=='PASS'and u['checks']==2812952 and u['coords']==200923 and u['scenarios']==8,'exact normalized/seam/pole/missing tile sample and need masks')
must(len(u['timings'])==6 and len({x['checksum']for x in u['timings']})==1,'microbench exact checksum')
summary=read(H/'summary.json');must(summary['complete']and summary['denied']==0 and len(summary['summary'])==54 and len(summary['oracles'])==6,'two complete 27 traced runs + oracles')
oracles={}
for r in summary['oracles']:
 must(r['mode']=='oracle' and r['scenario']=='oracle','actual uninstrumented control')
 if r['width']in oracles:must(oracles[r['width']]==r['exact'],'repeated oracle exact')
 oracles[r['width']]=r['exact']
seen=set();runs=[]
for mode in ('control','fix'):
 for w in (390,320,1440):
  a=gz(H/f'trace-{mode}-{w}.json.gz');must(len(a)==9,'nine calibrated runs per width/variant')
  for r in a:
   key=(r['mode'],r['width'],r['scenario'],r['rep']);must(key not in seen and key[0]==mode and key[1]==w,'unique traced case');seen.add(key);runs.append(r)
   must(r['exact']==oracles[w]and r['exact']['coverage']==1 and r['exact']['mode']=='settled','full exact RGBA vs Q234 oracle');must(r['natural']['coverage']==1 and r['natural']['status']=='ready','natural full detail restored')
   must(len(r['moves'])==42 and all(y>=x for x,y in zip(r['moves'],r['moves'][1:])),'actual fixed real pan path')
   o=r['observations'];t=r['trace'];m=r['metrics'];must(len(r['traceSha256'])==64 and r['traceRawCompressedBytes']>0,'raw local trace digest')
   marks={x['name']:x['start']for x in o['marks']};tm={x[0]:x[1]for x in t['marks']};t0=marks['q240:pan-start']
   for k in ('q240:pan-start','q240:pan-end','q240:detail-restored'):must(close(tm[k],marks[k]-t0,.25),'page/trace clock calibration '+k)
   must(any(x[2]=='CrRendererMain' for x in t['threads'])and any(x[2]=='VizCompositorThread'for x in t['threads']),'actual separated renderer/Viz threads')
   downs=[x for x in o['input']if x['type']=='pointerdown'];ups=[x for x in o['input']if x['type'] in ('pointerup','pointercancel')];inp=[x for x in o['input']if x['type']=='pointermove' and downs[0]['t']<=x['t']<=ups[-1]['t']];must(len(inp)==42 and len(ups)==1,'actual touch/mouse events')
   lo=inp[0]['t']-t0;hi=ups[-1]['t']-t0;must(m['active']==[lo,hi],'actual input-active range');must(close(m['activeMs'],hi-lo),'active duration')
   fs=[x for x in o['frames']if lo<=x['t']-t0<=hi];raf=[x['t']-t0 for x in fs];rg=[v-u for u,v in zip(raf,raf[1:])]
   bt=sorted(set(x[0]for x in t['begins']if lo<=x[0]<=hi));period=statistics.median([v-u for u,v in zip(bt,bt[1:])]);must(close(m['beginFramePeriodMs'],period)and 15<period<18,'actual BeginFrame period')
   must(m['rafMissedSlots']==sum(max(0,round(v/period)-1)for v in rg),'independent rAF missed interval count')
   must(close(m['output']['gaps']['max'],max(gaps(lo,hi,t['outputs'])))and m['output']['count']>5,'actual software output stall')
   observed=[x for i,x in enumerate(fs)if i and x['serial']!=fs[i-1]['serial']];dr=[x['t']-t0 for x in observed];must(close(m['mapObserved']['gaps']['max'],max(gaps(lo,hi,dr))),'observed new map frame gaps')
   must(m['observedRasterMsPer100kPixels']==stat([x['raster']*100000/(x['width']*x['height'])for x in observed if x['width']*x['height']>0]),'same-raster-pixel normalized diagnostic')
   must(m['previewEdge']==stat([max(x['width'],x['height'])for x in observed if x['quality']=='interactive']),'actual adaptive resolution')
   must(close(m['inputArrivalGap']['gaps']['max'],max(gaps(lo,hi,[x['t']-t0 for x in inp]))),'input arrival gap separate from output')
   must(m['inputsDuringLongestOutputGap']==sum(m['output']['longest'][0]<=x['t']-t0<=m['output']['longest'][1]for x in inp),'input count in longest output stall')
   must(close(m['restoredMsFromUp'],o['restored']-ups[-1]['t']) and m['restoredMsFromUp']>=150,'full ready restoration timing')
   full=[x['now']-t0 for x in o['frames']if x['now']-t0>=hi and x['quality']=='settled'and x['coverage']>=.999 and x['status']=='ready'];must(full and close(m['firstReadySampleMsFromUp'],min(full)-hi),'first observed full ready RAF')
   groups={
    'globe':[x[1:3]for x in t['spans']if x[0]=='q240:globe-total'],
    'geometry':[x[1:3]for x in t['spans']if x[0]=='q240:globe-geometry'],
    'rasterJS':[x[1:3]for x in t['spans']if x[0]=='q240:globe-raster'],
    'state':[x[1:3]for x in t['spans']if x[0]=='q240:render-state'],
    'charts':[x[1:3]for x in t['spans']if x[0]in ('q240:surface-chart','q240:interval-chart','q240:comparison-chart')],
    'snapshotVerify':[x[1:3]for x in t['spans']if x[0]in ('q240:snapshot-verify-js','q240:snapshot-overlap')],
    'rollupVerify':[x[1:3]for x in t['spans']if x[0]=='q240:rollup-verify-js'],
    'GC':[x[1:3]for x in t['native']if x[0]in ('MinorGC','MajorGC')and x[4]=='CrRendererMain'],
    'vizDraw':[x[1:3]for x in t['native']if x[0]=='Display::DrawAndSwap'],
    'workerTileGray':[x[1:3]for x in t['spans']if x[0]=='q240:tile-gray']
   }
   for k,v in groups.items():
    must(close(m['spans'][k]['unionMs'],union(v,lo,hi)),'independent trace union '+k)
    must(close(m['spans'][k]['longestOutputGapOverlapMs'],union(v,*m['output']['longest'])),'longest output overlap '+k)
    must(close(m['restoreSpans'][k],union(v,hi,o['restored']-t0)),'restoration phase overlap '+k)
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
    g=z['globe'];must(g['coarse']['cached']<=8 and g['fine']['cached']<=16 and g['decode']['peak']<=2,'resource cap remains')
    for n in ('globeCompressed','atlasCompressed','contextCompressed'):
     v=z[n];must(v['bytes']<=v['limit']['bytes']and v['peakBytes']<=v['limit']['bytes']and v['rejected']==0,'verified compressed cap')
   if r['scenario']=='steady':must(m['tileHTTP']==m['decodeDelta']==m['packageChunkHTTP']==0,'warm steady calibrated')
   elif r['scenario']=='cold':must(m['tileHTTP']==2 and m['decodeDelta']==2 and m['workerCoarseDelta']==m['workerFineDelta']==1,'real calibrated cold seam two decoded tiles')
   else:
    must(m['tileHTTP']==m['decodeDelta']==0 and m['packageChunkHTTP']>=5,'actual package prep while warm')
    must(m['spans']['snapshotVerify']['unionMs']+m['spans']['rollupVerify']['unionMs']>0 and m['spans']['state']['unionMs']>0 and m['spans']['charts']['unionMs']>0,'actual package decode and chart render')
    must(marks['q240:pan-start']<marks['q240:release-package']<marks['q240:chart-input']<marks['q240:pan-end'],'actual gated release/chart during pan')
    must(r['swap']['afterSwap']==r['exact'],'post-lease successful same pixel retry')
   q=next(x for x in summary['summary']if (x['mode'],x['width'],x['scenario'],x['rep'])==key);must(q['metrics']==m,'summary exact raw metrics')
must(len(seen)==54,'all 54 unique scenarios')
for mode in ('control','fix'):
 for w in (320,390,1440):
  for scenario in ('steady','package','cold'):must({r['rep']for r in runs if r['mode']==mode and r['width']==w and r['scenario']==scenario}=={1,2,3},'three actual repetitions')
# Independent CPU profile sample weight reproduction, including idle/program/GC.
cpuTotal=0
for name,count in [('cpu-profile.json.gz',3),('cpu-pair.json.gz',6)]:
 c=gz(H/name);must(c['complete']and c['denied']==0 and len(c['results'])==count,'actual uninstrumented CPU repeats');cpuTotal+=c['checks']
 for r in c['results']:
  must(r['exact']==oracles[390],'CPU run exact source/candidate pixel');p=r['cpu'];nodes={x['id']:x for x in p['nodes']};parent={ch:x['id']for x in p['nodes']for ch in x.get('children',[])};weights=collections.Counter();drawInclusive=0
  must(len(p['samples'])==len(p['timeDeltas'])and len(p['samples'])>100,'raw CPU samples')
  for id,d in zip(p['samples'],p['timeDeltas']):
   f=nodes[id]['callFrame'];weights[(f['functionName'],f['url'].split('/')[-1],f['lineNumber'])]+=d
   k=id
   while k in nodes:
    q=nodes[k]['callFrame']
    if q['functionName']=='draw' and q['url'].endswith('/globe.js'):
     drawInclusive+=d;break
    k=parent.get(k)
  must(p['drawInclusiveSampleUs']==drawInclusive,'independent inclusive draw samples')
  must(p['reliefSelfSampleUs']==sum(v for k,v in weights.items()if k[0]in ('fastRelief','pairFine','pairCoarse') and k[1]=='globe.js'),'independent relief self')
  must(p['geometrySelfSampleUs']==sum(v for k,v in weights.items()if k[0]=='geometry' and k[1]=='globe.js'),'independent geometry self')
  for x in p['top']:must(x['sampleUs']==weights[(x['fn'],x['url'],x['line'])],'independent CPU self sample weight')
  must(any(x['fn']=='draw'for x in p['top'])and any(x['fn']in ('fastRelief','pairFine','pairCoarse')for x in p['top']),'actual relief hot function sample')
layers=read(H/'layers.json');must(layers['complete']and layers['denied']==0 and len(layers['results'])==6,'actual all layer proof')
for w in (390,320,1440):
 a,b=[r for r in layers['results']if r['width']==w]
 must(a['mode']=='oracle' and b['mode']=='fix-plain' and a['views']==b['views'],'exact four settled layer sha')
 must([x['layer']for x in a['views']]==['world','elevation','thermal','environment'],'four actual layers')
 must({k:v for k,v in a['views'][0].items()if k!='layer'}==oracles[w],'same calibrated actual world oracle')
must([r['mode']for r in gz(H/'cpu-pair.json.gz')['results']]==['oracle','fix-plain','fix-plain','oracle','oracle','fix-plain'],'paired CPU ABBAAB order')
if len(sys.argv)>1:
 sys.path.insert(0,str(H));from instrument import q210
 w=P(sys.argv[1]);sourceDir=P(sys.argv[2])
 for n,p in proof.items():
  store=sourceDir if n=='source'else w/n;ptr,ds,_=q210.validate_store(store);must(ptr==p['pointer'],'actual pointer')
  for e,d in zip(p['editions'],ds):
   must(d==e['descriptor'],'actual stage file inventory');rows,days,rollups=q210.rows_of(store,e['id'])
   must(sha(pack([[k,rows[k]['utcMs'],sha(pack(rows[k])),sha(pack(rollups[k])),k in days]for k in sorted(rows)]))==e['record']['recordDigest'],'actual all rows/rollups')
print(json.dumps({'status':'PASS','checks':checks,'tracedBrowserChecks':summary['checks'],'cpuBrowserChecks':cpuTotal,'layerBrowserChecks':layers['checks'],'unitChecks':u['checks'],'actualFullStage':len(sys.argv)>1},ensure_ascii=False))
