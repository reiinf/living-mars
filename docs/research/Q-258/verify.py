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
proof=gz(H/'stage-proof.json.gz');must(set(proof)=={'sourceTrace','sourcePlain','sourceGen4','safe-gen4','control','oracle','broad-candidate','broad-plain','broad-gen4','candidate','worker-plain','gen4'},'actual twelve staged stores')
q252=gz(H.parent/'Q-252/stage-proof.json.gz')
old={e['record']['manifestSha256']:e for e in q252['source']['editions']+q252['source4']['editions']}
pinned={'sourceTrace':'candidate','sourcePlain':'safe-plain','sourceGen4':'gen4','oracle':'safe-plain'}
def find(store,m):
 return next(x['descriptor']for x in store['editions']if x['record']['manifestSha256']==m)
for n,p in proof.items():
 must(p['pointer']['active']==p['editions'][0]['id']and p['pointer']['previous']==p['editions'][1]['id'],'immutable pointer')
 for e in p['editions']:
  d=e['descriptor'];m=d['manifestSha256'];must(sha(pack(d))==e['id'],'descriptor content address');must(e['record']==old[m]['record'],'exact Q252 frame and rollup rows')
  b=old[m]['descriptor'];must(all(d[k]==b[k]for k in ('identity','coverage','sharedAssets','sharedChunks','manifestSha256')),'same physical records and immutable maps')
  must(sha(pack(d['sharedAssets']['files']))==d['sharedAssets']['bundle'],'exact shared asset bundle')
  if n in pinned:must(d['files']==find(q252[pinned[n]],m)['files'],'exact published Q252 source')
  elif n in ('control','safe-gen4'):
   ref=find(proof['sourceTrace' if n=='control' else 'sourceGen4'],m);must(set(d['files'])==set(ref['files']),'Q252 safety no file addition')
   must({k for k in d['files']if d['files'][k]!=ref['files'][k]}=={'src/globe.js','src/preview-controller.js'},'same Q252 safety patch applied to both branches')
   must(d['researchSourceSha256']['Q-252/safety.py']==sha((H.parent/'Q-252/safety.py').read_bytes()),'actual published safety pin')
  elif n in ('broad-candidate','broad-plain','broad-gen4'):
   ref=find(proof[{'broad-candidate':'control','broad-plain':'sourcePlain','broad-gen4':'safe-gen4'}[n]],m);must(set(d['files'])==set(ref['files']),'no added/removed files')
   must({k for k in d['files']if d['files'][k]!=ref['files'][k]}=={'src/globe.js','src/preview-controller.js','src/preview-raster.js'},'only presentation demand/resume modules changed')
   must(d['researchSourceSha256']['Q-258/patch.py']==sha((H/'patch.py').read_bytes()),'actual demand source pin')
   must(d['researchSourceSha256']['Q-252/safety.py']==sha((H.parent/'Q-252/safety.py').read_bytes()),'candidate also includes tested safety')
  else:
   ref=find(proof[{'candidate':'broad-candidate','worker-plain':'broad-plain','gen4':'broad-gen4'}[n]],m)
   must(set(d['files'])==set(ref['files']),'target gate no added files')
   must({k for k in d['files']if d['files'][k]!=ref['files'][k]}=={'src/globe.js','src/preview-controller.js','src/preview-raster.js'},'only exact tier gate changed')
   must(d['researchSourceSha256']['Q-258/gate.py']==sha((H/'gate.py').read_bytes()),'actual targeted gate source pin')
   must(d['researchSourceSha256']['Q-252/safety.py']==sha((H.parent/'Q-252/safety.py').read_bytes()),'target also includes tested safety')
   original=next(x for x in proof['sourceTrace' if n=='candidate'else 'sourcePlain' if n=='worker-plain'else 'sourceGen4']['editions']if x['record']['manifestSha256']==m)
   must(e['hotBodySha256']==original['hotBodySha256'] and e['hotBodyBytes']==original['hotBodyBytes']==6381,'exact original Q252 fast body, no duplicated arrays')
  must(d['sharedAssets']['files']['mars-viking.jpg']==b['sharedAssets']['files']['mars-viking.jpg'],'base JPEG untouched')
  for k in d['files']:must(not any(x in k.split('/')for x in ('world.js','checkpoint-cache.js','water-replay.js','hydrology.js','checkpoints')),'client solver absent')
must(proof['worker-plain']['pointer']['previous'] not in proof['gen4']['pointer']['retained'],'first old worker shell retired')
must(proof['worker-plain']['pointer']['active'] in proof['gen4']['pointer']['retained'],'same warm worker shell retained')
u=read(H/'unit.json');must(u['status']=='PASS' and u['checks']==1365 and u['frames']==56 and u['pixels']==15821904 and u['resumes']==4 and u['maskPixels']==1372256,'exact original Q240 full worker pixels and exact masks/resume with changed actual typed references')
must(u['memory']['tileBytes']==8*1536**2 and u['memory']['geometryBytes']<=600**2*32,'unit worker memory caps')
broad=read(H/'broad-summary.json');must(broad['scope']=='all 18 completed 390 cases' and len(broad['summary'])==18,'all broad first-width paired cases, not selected winners')
broadRuns=[]
for mode in ('control','candidate'):
 rows=gz(H/f'broad-{mode}-390.json.gz');must(len(rows)==9,'all three repeats broad 390 each scenario')
 for r in rows:
  must(r['mode']==mode and r['width']==390 and r['exact']['coverage']==1,'broad actual full ready')
  m=r['metrics'];o=r['observations'];t=r['trace'];hi=next(x['t']for x in o['input']if x['type']=='pointerup' or x['type']=='pointercancel')-next(x['start']for x in o['marks']if x['name']=='q240:pan-start')
  must(close(m['restoredMsFromUp'],o['restored']-next(x['t']for x in o['input']if x['type']=='pointerup' or x['type']=='pointercancel')),'broad independent restore')
  if mode=='candidate':must(m['workerDelta']['demandAccepted']==0 and any(x[0]=='q258:demand-scan'for x in t['spans']),'broad scan unnecessary, no actual demand')
  must(next(x['metrics']for x in broad['summary']if (x['mode'],x['scenario'],x['rep'])==(mode,r['scenario'],r['rep']))==m,'broad summary exact')
  broadRuns.append(r)
for c in ('steady','package','cold'):
 for rep in (1,2,3):
  a,b=[next(x for x in broadRuns if (x['mode'],x['scenario'],x['rep'])==(mode,c,rep))for mode in ('control','candidate')]
  must(a['exact']==b['exact'] and a['natural']==b['natural'],'broad image exact, not discarded for correctness')
s=read(H/'summary.json');must(s['complete']and s['denied']==0 and len(s['summary'])==54 and len(s['oracles'])==3,'54 traced calibration scenarios + 3 actual oracles')
oracles={r['width']:r['exact']for r in s['oracles']}
for w in (390,320,1440):
 prev=gz(H.parent/'Q-252'/f'trace-candidate-{w}.json.gz');must(oracles[w]==prev[0]['exact'],'exact Q252 archived oracle')
seen=set();runs=[];workerRuns=0
for mode in ('control','candidate'):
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
    'demandGeometry':[x[1:3]for x in t['spans']if x[0]=='q258:demand-geometry'],
    'demandScan':[x[1:3]for x in t['spans']if x[0]=='q258:demand-scan'],
    'demandApply':[x[1:3]for x in t['spans']if x[0]=='q258:demand-apply'],
    'finalCommit':[x[1:3]for x in t['spans']if x[0]=='q252:final-commit'],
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
   must(close(m['mainRenderWorkMs'],union(groups['globe']+groups['workerCommit']+groups['mirrorCopy']+groups['finalCommit']+groups['demandApply'],lo,hi)),'main rendering union excludes worker')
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
   must(close(m['postUpMainRenderWorkMs'],union(groups['globe']+groups['workerCommit']+groups['mirrorCopy']+groups['finalCommit']+groups['demandApply'],hi,o['restored']-t0)),'independent post-up main time')
   must(close(m['restoreOutputGap']['gaps']['max'],max(gaps(hi,o['restored']-t0,t['outputs']))),'post-up software output')
   must(m['workerDelta']['submitted']>0 and m['workerDelta']['painted']>0,'actual completed worker previews')
   must(m['workerDelta']['submitted']>=m['workerDelta']['painted'] and m['workerMirrorPeakBytes']<=8*1536**2,'one active bounded mirror')
   must(m['workerExtraPeakBytes']<=2*(4147200+8*1536**2)+600000*36+600**2*4+513**2*5*4,'conservative explicit worker peak')
   must(m['workerExtraConservativePeakBytes']<=m['workerExtraPeakBytes']+8*1536**2,'bounded possible retained mirror refs')
   must(any(x[0]=='q246:worker-raster'and 'Worker'in x[3]for x in t['spans'])and any(x[0]=='q246:worker-commit'and x[3]=='CrRendererMain'for x in t['spans']),'actual off-main compute + main commit')
   must(m['workerObservedFrames']==sum(x.get('renderer')=='worker'for x in observed),'actual worker visible frames')
   for x in observed:
    if x.get('renderer')=='worker':
     must(x['quality']=='interactive' and x['width']<=600 and x['height']<=600,'worker only bounded preview')
     must(max(x['width'],x['height'])<=x['previewOriginal']and max(x['width'],x['height'])>=min(x['previewOriginal'],280),'unchanged preview resolution bounds')
   final=[x for i,x in enumerate(o['frames'])if i and x['serial']!=o['frames'][i-1]['serial']and x.get('renderer')=='worker-final'and x['now']>=hi+t0]
   must(m['finalObserved']==final and m['finalObservedFrames']==len(final),'actual final visible serials')
   must(m['promotionHeldPeakBytes']<=600000*4 and m['finalPeakExplicitBytes']<=4147200+8*1536**2+600000*36+513**2*5*4,'actual full memory cap incl transfer')
   ag=r['after']['globe'];must(m['settledExplicitRendererBytes']==sum(ag[k]for k in ('geometryBytes','imageDataBytes','canvasBytes'))+ag['previewWorker']['extraBytes']+ag['previewWorker'].get('promotionHeldBytes',0),'reported post-settle explicit reference sum')
   must(m['workerDelta']['finalSubmitted']>=m['workerDelta']['finalPainted'],'bounded final accounting')
   if m['workerDelta']['finalPainted']:
    must(final and groups['finalCommit'] and all(x['quality']=='settled'and x['width']*x['height']<=600000 and x['solarInstant']==x['staticFrame'] for x in final),'actual full worker commit exact time and extent')
    must(all(x['width']==r['natural']['size'][0] and x['height']==r['natural']['size'][1] for x in final),'no resolution reduction')
    must(all(x[3]=='CrRendererMain' for x in t['spans'] if x[0]=='q252:final-commit'),'actual final main commit thread')
    must(m['restoreSpans']['previewWorkerRaster']>0,'real worker compute after release')
   expectedFine=[x[0]-hi for x in t['tileRequests']if lo<=x[0]<=o['restored']-t0 and '/detail-fine/'in x[1]]
   expectedCoarse=[x[0]-hi for x in t['tileRequests']if lo<=x[0]<=o['restored']-t0 and '/detail/'in x[1]]
   must(m['fineRequestMsFromUp']==expectedFine and m['coarseRequestMsFromUp']==expectedCoarse,'independent actual CDP geographic tile request time')
   if mode=='candidate':
    workerRuns+=1
    a=m['workerDelta'];dd=m['demandDelta'];must(0<=a['gatedFinals']<=a['finalSubmitted'],'only actual tier-transition final scan')
    if a['gatedFinals']:must(any(x[0]=='q258:demand-scan' and 'Worker'in x[3]for x in t['spans']),'actual exact full demand scan off main')
    else:must(not groups['demandScan'] and not a['demandAccepted'],'gate off retains Q252 fast final path')
    if final:
     prev=next(x for x in reversed(o['frames'])if x['quality']=='interactive'and x['now']<final[0]['now'])
     must(bool(a['gatedFinals'])==(prev['fineWeight']==0 and final[0]['fineWeight']>0),'actual prior visible fineWeight omitted tier exactly when gated')
    must(a['demandAccepted']==dd['accepted'] and a['demandMissing']==dd['loadsPlanned'] and a['demandResumed']==dd['resume'],'actual mask accounting')
    must(0<=a['demandMissing']<=2*a['demandAccepted'] and a['demandAccepted']<=a['gatedFinals'] and a['demandResumed']<=a['demandAccepted'],'bounded one prefetch per final job <=2 new tiles')
    must(m['demandPeakBytes']<=4147200+8*1536**2+600000*36+513**2*5*4,'paused geometry explicit memory cap')
    if a['demandAccepted']:
     must(groups['demandApply'] and groups['demandGeometry'] and all('Worker'in x[3]for x in t['spans']if x[0]=='q258:demand-geometry')and all(x[3]=='CrRendererMain'for x in t['spans']if x[0]=='q258:demand-apply'),'actual full projected demand dispatched on main')
     must(a['demandWaitMs']>=0 and a['demandWaitMs']<=500*a['demandAccepted'],'bounded overall deadline, actual wait')
     if dd['allReady'] and r['scenario']=='cold' and w==1440:must(expectedFine and m['demandRasterAfterApply'] and min(expectedFine)+hi<min(x[0]for x in m['demandRasterAfterApply']),'actual verified fine HTTP before resumed full raster')
   else:must(m['workerDelta']['demandAccepted']==0 and not groups['demandScan'] and not groups['demandApply'],'control Q252 safety without demand')
   # Independently validate any observed old-frame sample was painted BEFORE new
   # app state render. Previously completed image may wait, stale new commit may not.
   for x in observed:
    if x.get('solarInstant')and x.get('staticFrame')and x['solarInstant']!=x['staticFrame']:
     kind='q252:final-commit'if x.get('renderer')=='worker-final'else'q246:worker-commit'if x.get('renderer')=='worker'else'q240:globe-total'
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
must(len(seen)==54 and workerRuns==27,'all worker and control scenarios');must(any(r['mode']=='candidate'and r['width']==1440 and r['scenario']=='cold'and r['metrics']['demandDelta']['allReady']>0 for r in runs),'nonvacuous actual desktop cold ready demand')
for w in (390,320,1440):
 for c in ('steady','package','cold'):
  anyFinal=False
  for rep in (1,2,3):
   a,b=[next(x for x in runs if (x['mode'],x['width'],x['scenario'],x['rep'])==(mode,w,c,rep)) for mode in ('control','candidate')]
   ca,cb=a['naturalCamera'],b['naturalCamera'];must(all(close(ca[k],cb[k],1e-14) for k in ('yaw','tilt','zoom')) and all(ca[k]==cb[k]for k in ca if k not in ('yaw','tilt','zoom')) and a['natural']==b['natural'],'actual natural endpoint exact RGBA, not just independent later reset; only floating camera tolerance')
   anyFinal|=b['metrics']['workerDelta']['finalPainted']>0
  must(anyFinal,'nonvacuous final worker on each viewport/scenario')
# Separate calibrated 433% tier-transition actual pairs. Both branches
# have the same missing fine demand because actual moving fineWeight=0.
tier=read(H/'tier-summary.json');must(tier['complete']and tier['denied']==0 and len(tier['summary'])==6 and len(tier['oracles'])==1,'six actual separate controlled tier cases + oracle')
tierRuns=[]
for mode in ('control','candidate'):
 rows=gz(H/f'tier-{mode}.json.gz');must(len(rows)==3,'all three tier repeats each branch')
 for r in rows:
  must(r['mode']==mode and r['width']==1440 and r['scenario']=='cold'and r['natural']['zoom']=='433%'and r['exact']==tier['oracles'][0]['exact'],'actual controlled real zoom and exact oracle')
  m=r['metrics'];o=r['observations'];t=r['trace'];t0=next(x['start']for x in o['marks']if x['name']=='q240:pan-start');up=next(x['t']for x in o['input']if x['type']in ('pointerup','pointercancel'));hi=up-t0
  must(len(r['moves'])==42 and close(m['restoredMsFromUp'],o['restored']-up),'real controlled pan/up-to-ready timing')
  must(close(m['restoreOutputGap']['gaps']['max'],max(gaps(hi,o['restored']-t0,t['outputs']))),'independent tier software post-up output gap')
  must(all(x['fineWeight']==0 for x in o['frames']if x['quality']=='interactive'and x['t']-t0>=m['active'][0]),'both actual moving previews omitted fine throughout')
  finals=[x for i,x in enumerate(o['frames'])if i and x['serial']!=o['frames'][i-1]['serial']and x['renderer']=='worker-final'and x['now']>=up]
  must(finals and finals[0]['fineWeight']>0,'actual original full extent uses fine tier')
  must(m['fineRequestMsFromUp'] and m['fineRequestMsFromUp'][0]>0,'same actual missing fine requested only after release')
  must(m['staleCommitCount']==0 and r['natural']['coverage']==1,'no stale full image and actual ready')
  if mode=='control':
   must(finals[0]['coverage']<1 and any(x['renderer']=='main'and x['quality']=='settled'and x['coverage']>=.999 for x in o['frames']if x['now']>=finals[0]['now']),'actual Q252 partial full then main refinement')
   must(m['workerDelta']['demandAccepted']==0,'no original prefetch')
  else:
   must(m['workerDelta']['gatedFinals']>=1 and m['workerDelta']['demandAccepted']==1 and m['workerDelta']['demandMissing']==1 and m['workerDelta']['demandResumed']==1,'one actual exact missing tile and same-job resume')
   must(m['demandRasterAfterApply'] and m['fineRequestMsFromUp'][0]+hi<min(x[0]for x in m['demandRasterAfterApply']),'actual exact fine HTTP before resumed full raster')
   if m['demandDelta']['allReady']:must(finals[0]['coverage']==1,'first full worker ready after verified early demand')
  must(next(x['metrics']for x in tier['summary']if (x['mode'],x['rep'])==(mode,r['rep']))==m,'exact tier summary')
  tierRuns.append(r)
for rep in (1,2,3):
 a,b=[next(x for x in tierRuns if (x['mode'],x['rep'])==(mode,rep))for mode in ('control','candidate')]
 must(a['natural']==b['natural'] and sorted(x['rel']for x in a['network']if '/detail/'in x['rel']or '/detail-fine/'in x['rel'])==sorted(x['rel']for x in b['network']if '/detail/'in x['rel']or '/detail-fine/'in x['rel']),'actual natural pixel and exact same tile leaves in both controlled branches')
must(any(r['mode']=='candidate'and r['metrics']['demandDelta']['allReady'] for r in tierRuns),'nonvacuous ready early verified tile tier')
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
must(set(x['kind']for x in g['races'])=={'time','ready','layer','pointer','tile','refresh','timeout'},'actual final races')
for r in g['races']:
 must(r['held']['busy'] and r['held']['quality']=='interactive' and r['held']['worker']['promotionActive'],'real transferred full result held with lease')
 if r['kind']=='refresh':must(r['result']['retry'],'refresh while final lease held, successful exact retry')
 else:must(r['held']['id'] not in r['result']['paintIds'] and r['result']['worker']['finalCanceled']>r['before']['finalCanceled'],'stale final canceled, never painted')
 must(r['result']['worker']['promotionHeldBytes']==0 and r['result']['quality']=='settled','no leaked pending result')
 if r['kind']=='ready':must(r['held']['worker']['readyPromotion'] and r['held']['worker']['promotionHeldBytes']==r['held']['bytes'],'actual ready full buffer held before cancellation')
 if r['kind']=='tile':must(r['result']['fineCached']>r['held']['fineCached'],'actual new decoded tile invalidates final snapshot')
 if r['kind']=='timeout':must(r['result']['worker']['timeouts']>r['before']['timeouts'],'actual timeout')
must(set((r['kind'],r['width'])for r in g['safety'])=={('normal',390),('normal',320),('normal',1440),('wire',390),('canvas',390)},'separate safety normal/fault actual tests')
for r in g['safety']:
 must(r['exact']==oracles[r['width']] and len(r['result']['opaque'])>5 and all(x==255 for x in r['result']['opaque']),'separate safety exact full and opaque sampled Canvas center')
 if r['kind']=='normal':must(r['result']['worker']['finalPainted']>r['before']['finalPainted'] and r['result']['renderer']=='worker-final','normal safe promotion')
 else:must(r['result']['worker']['finalCanceled']>r['before']['finalCanceled'] and r['result']['worker']['finalPainted']==r['before']['finalPainted'] and r['result']['renderer']=='main','actual fail closed hardening')
a,b=g['caps'];must(a['exact']==b['exact'] and b['natural']['size'][0]*b['natural']['size'][1]>600000,'actual full cap fallback exact')
must(b['after']['promotionCapRejects']>b['before']['promotionCapRejects'] and b['after']['finalPainted']==b['before']['finalPainted'],'oversize full output main fallback')

tr=g['transport'];must(len(tr['results'])==2 and tr['results'][1]['scarA']>0 and any(x['demand']for x in tr['results']),'actual worker transport including scar and paused demand')
for v in tr['results']:
 if v['demand']:
  d=v['demand'];must(d['maskA']==d['maskB']and d['fineA']==d['fineB']and len(d['arrived'])==d['missing']<=2 and d['id']==d['resumedId'] and d['memory']['geometryBytes']>0,'actual exact mask and same job resume with newly verified tiles')
for v in tr['results']:must(v['diffs']==0 and v['shaA']==v['shaB']and v['coarseA']==v['coarseB']and v['fineA']==v['fineB']and v['scarA']==v['scarB'] and v['final'] and v['memory']['geometryBytes']==v['memory']['imageBytes']==0,'actual raw final raster transport parity')
must(set(r['kind']for r in g['maskRaces'])=={'pointer','time','layer','ready','late','refresh'},'actual mask lease races')
for r in g['maskRaces']:
 h=r['held'];v=r['result'];mask=h['mask'];must(h['busy'] and 0<mask['missing']<=2 and mask['loaded']+mask['missing']<=8,'actual bounded exact mask and busy lease')
 if r['kind'] in ('pointer','time','layer'):
  d=r['delivered'];must(d['receivedBefore']==d['receivedAfter'] and d['acceptedBefore']==d['acceptedAfter'] and mask['id'] not in v['ids'],'old demand generation never enqueues or paints')
 else:
  must(h['quality']=='interactive'and h['worker']['demandWaiting']and h['worker']['awaitingDemand'] and len(r['gated'])==1,'actual paused worker and held real tile request')
  url=r['gated'][0];row,col=map(int,url.rsplit('/',1)[1].split('.')[0].split('-'));must(mask['fineNeeded'][row*8+col]>0,'actual HTTP tile belongs to exact current mask')
  must(not v['worker']['demandLease']and not v['worker']['demandWaiting']and r['exact']['coverage']==1,'no leaked demand and exact full ready')
  if r['kind']=='ready':must(v['worker']['demandStats']['allReady']>r['before']['demandStats']['allReady'],'actual verified tile received before resume')
  if r['kind']=='late':must(v['worker']['demandStats']['deadline']>r['before']['demandStats']['deadline'],'bounded late verified tile path')
  if r['kind']=='refresh':must(v['retry'],'actual demand lease rejects refresh, exact retry')
if len(sys.argv)>1:
 sys.path.insert(0,str(H));from patch import q210
 w=P(sys.argv[1]);sourceDirs={'sourceTrace':P(sys.argv[2]),'sourcePlain':P(sys.argv[3]),'sourceGen4':P(sys.argv[4])}
 for n,p in proof.items():
  store=sourceDirs.get(n,w/n);ptr,ds,_=q210.validate_store(store);must(ptr==p['pointer'],'actual pointer')
  for e,d in zip(p['editions'],ds):
   must(d==e['descriptor'],'actual stage file inventory');t=(store/'releases'/e['id']/'src/preview-raster.js').read_text();hot=None
   if ' function renderOriginal(input){' in t:hot=t[t.index(' function renderOriginal(input){'):t.index(' function renderPlanned(')].replace('renderOriginal(input)','render(input)')
   elif ' function render(input){' in t:hot=t[t.index(' function render(input){'):t.index(' return {sync,render,memory};')]
   must(e['hotBodySha256']==(sha(hot.encode())if hot is not None else None) and e['hotBodyBytes']==(len(hot.encode())if hot is not None else 0),'actual original hot body bytes')
   rows,days,rollups=q210.rows_of(store,e['id'])
   must(sha(pack([[k,rows[k]['utcMs'],sha(pack(rows[k])),sha(pack(rollups[k])),k in days]for k in sorted(rows)]))==e['record']['recordDigest'],'actual all rows/rollups')
print(json.dumps({'status':'PASS','checks':checks,'tracedBrowserChecks':s['checks'],'tierBrowserChecks':tier['checks'],'guardBrowserChecks':g['checks'],'unitChecks':u['checks'],'actualFullStage':len(sys.argv)>1},ensure_ascii=False))
