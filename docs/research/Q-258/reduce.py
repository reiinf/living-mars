#!/usr/bin/env python3
"""Archive compact selected trace events and independently recompute metrics.
Trace wall ranges overlap; unions never sum nested events as exclusive CPU."""
from pathlib import Path as P
import json,gzip,hashlib,math,sys,statistics,collections
def stat(xs):
 s=sorted(xs);return {'count':len(s),'p50':s[len(s)//2]if s else None,'p95':s[max(0,math.ceil(.95*len(s))-1)]if s else None,'max':s[-1]if s else None}
def union(intervals,a,b):
 vals=sorted((max(a,x),min(b,y))for x,y in intervals if y>a and x<b);out=0;last=None
 for x,y in vals:
  if y<=x:continue
  if last is None or x>last:out+=y-x;last=y
  elif y>last:out+=y-last;last=y
 return out
def gap(a,b,times):
 selected=sorted(set(t for t in times if a<=t<=b));p=[a,*selected,b];g=[y-x for x,y in zip(p,p[1:])];mx=max(range(len(g)),key=g.__getitem__)
 return {'count':len(selected),'gaps':stat(g),'longest':[p[mx],p[mx+1]],'interior':stat([y-x for x,y in zip(selected,selected[1:])]),'over110ms':sum(x>110 for x in g)}
def select_trace(raw):
 events=raw['traceEvents'];start=next(x for x in events if x['name']=='q240:pan-start' and x['ph']=='I');end=next(x for x in events if x['name']=='q240:pan-end' and x['ph']=='I');restored=next(x for x in events if x['name']=='q240:detail-restored' and x['ph']=='I')
 t0=start['ts'];main=(start['pid'],start['tid']);rel=lambda x:(x-t0)/1000
 threads={(e['pid'],e['tid']):e['args'].get('name','')for e in events if e['name']=='thread_name'}
 win=(t0-2000000,restored['ts']+150000)
 spans=[];openSpans=collections.defaultdict(list);marks=[];pipeline=[];outputs=[];draws=[];begins=[];native=[];tileRequests=[]
 for e in events:
  n=e['name'];ph=e['ph'];ts=e.get('ts',0);thread=(e.get('pid'),e.get('tid'));name=threads.get(thread,'')
  if n.startswith(('q240:','q246:','q252:','q258:')):
   if ph=='I':marks.append([n,rel(ts)])
   elif ph in ('b','e'):
    k=(n,thread,str(e.get('id2',e.get('id'))))
    if ph=='b':openSpans[k].append(ts)
    elif openSpans[k]:
     a=openSpans[k].pop()
     if ts>=win[0] and a<=win[1]:spans.append([n,rel(a),rel(ts),name])
   elif ph=='X':spans.append([n,rel(ts),rel(ts+e.get('dur',0)),name])
  if n=='ResourceSendRequest' and win[0]<=ts<=win[1]:
   d=e.get('args',{}).get('data',{});url=d.get('url','')
   if '/detail/'in url or '/detail-fine/'in url:tileRequests.append([rel(ts),url.split('/shared-assets/')[-1],d.get('requestId')])
  if n=='PipelineReporter' and ph=='b' and thread[0]==main[0]:
   d=e.get('args',{}).get('frame_reporter',{})
   if win[0]<=ts<=win[1]:pipeline.append([rel(ts),d.get('frame_source'),d.get('frame_sequence'),d.get('layer_tree_host_id'),d.get('state'),d.get('affects_smoothness'),d.get('frame_type'),d.get('has_high_latency')])
  if n=='Graphics.Pipeline' and ph=='X' and e.get('args',{}).get('chrome_graphics_pipeline',{}).get('step')=='STEP_FINISH_BUFFER_SWAP' and win[0]<=ts<=win[1]:outputs.append(rel(ts+e.get('dur',0)))
  if n in ('DrawFrame','BeginFrame') and ph=='I' and thread[0]==main[0] and win[0]<=ts<=win[1]:
   (draws if n=='DrawFrame'else begins).append([rel(ts),e.get('args',{}).get('frameSeqId'),e.get('args',{}).get('layerTreeId')])
  if ph=='X' and ts+e.get('dur',0)>=win[0] and ts<=win[1]:
   selectedMain=thread==main and n in ('FunctionCall','v8.callFunction','FireAnimationFrame','MinorGC','MajorGC','UpdateLayoutTree','Layout','PrePaint','Paint','LayerTreeHost::WaitForCommitCompletion','ProxyMain::BeginMainFrame','WidgetBaseInputHandler::OnHandleInputEvent','EventDispatch')
   selectedComp=n in ('RasterTask','Display::DrawAndSwap','SoftwareRenderer::DoDrawQuad') and (thread[0]==main[0] or name=='VizCompositorThread')
   if selectedMain or selectedComp:
    fn=e.get('args',{}).get('data',{}).get('functionName','') if n=='FunctionCall' else ''
    native.append([n,rel(ts),rel(ts+e.get('dur',0)),e.get('tdur',0)/1000,name,fn])
 return {'main':list(main),'threads':[[*k,v]for k,v in threads.items()],'traceDuration':rel(restored['ts']),'marks':marks,'spans':spans,'pipeline':pipeline,'outputs':outputs,'draws':draws,'begins':begins,'native':native,'tileRequests':tileRequests}
def metrics(run,trace):
 o=run['observations'];t0=next(m['start']for m in o['marks']if m['name']=='q240:pan-start')
 # Relative page clock aligned to actual trace Pan-start mark.
 downs=[x for x in o['input']if x['type']=='pointerdown'];ups=[x for x in o['input']if x['type'] in ('pointerup','pointercancel')];inp=[x for x in o['input']if x['type']=='pointermove' and downs[0]['t']<=x['t']<=ups[-1]['t']]
 a=(inp[0]['t']if inp else o['start'])-t0;b=(ups[-1]['t']if ups else o['end'])-t0
 frames=[x for x in o['frames']if a<=x['t']-t0<=b];raf=[x['t']-t0 for x in frames];rg=[v-u for u,v in zip(raf,raf[1:])]
 observedFrames=[x for i,x in enumerate(frames)if i and x['serial']!=frames[i-1]['serial']]
 draws=[x['t']-t0 for x in observedFrames]
 normalizedRaster=stat([x['raster']*100000/(x['width']*x['height'])for x in observedFrames if x['width']*x['height']>0])
 previewEdge=stat([max(x['width'],x['height'])for x in observedFrames if x['quality']=='interactive'])
 out=gap(a,b,trace['outputs']);drawgap=gap(a,b,draws);rgap=gap(a,b,raf)
 inputTimes=[x['t']-t0 for x in inp];eventTimes=[x['eventTime']-t0 for x in inp]
 inputGap=gap(a,b,inputTimes);eventGap=stat([y-x for x,y in zip(eventTimes,eventTimes[1:])])
 execRaf=gap(a,b,[x['now']-t0 for x in frames])
 worstInputCount=sum(out['longest'][0]<=x<=out['longest'][1] for x in inputTimes)
 main=trace['native'];sp=trace['spans'];groups={
  'globe':[(x[1],x[2])for x in sp if x[0]=='q240:globe-total'],
  'workerCommit':[(x[1],x[2])for x in sp if x[0]=='q246:worker-commit'],
  'demandGeometry':[(x[1],x[2])for x in sp if x[0]=='q258:demand-geometry'],
  'demandScan':[(x[1],x[2])for x in sp if x[0]=='q258:demand-scan'],
  'demandApply':[(x[1],x[2])for x in sp if x[0]=='q258:demand-apply'],
  'finalCommit':[(x[1],x[2])for x in sp if x[0]=='q252:final-commit'],
  'mirrorCopy':[(x[1],x[2])for x in sp if x[0]=='q246:asset-copy'],
  'previewWorkerGeometry':[(x[1],x[2])for x in sp if x[0]=='q246:worker-geometry'],
  'previewWorkerRaster':[(x[1],x[2])for x in sp if x[0]=='q246:worker-raster'],
  'geometry':[(x[1],x[2])for x in sp if x[0]=='q240:globe-geometry'],
  'rasterJS':[(x[1],x[2])for x in sp if x[0]=='q240:globe-raster'],
  'globeDOM':[(x[1],x[2])for x in sp if x[0]=='q240:globe-ui'],
  'blit':[(x[1],x[2])for x in sp if x[0]=='q240:globe-blit'],
  'state':[(x[1],x[2])for x in sp if x[0]=='q240:render-state'],
  'charts':[(x[1],x[2])for x in sp if x[0] in ('q240:surface-chart','q240:interval-chart','q240:comparison-chart')],
  'snapshotVerify':[(x[1],x[2])for x in sp if x[0] in ('q240:snapshot-verify-js','q240:snapshot-overlap')],
  'rollupVerify':[(x[1],x[2])for x in sp if x[0]=='q240:rollup-verify-js'],
  'GC':[(x[1],x[2])for x in main if x[0] in ('MinorGC','MajorGC') and x[4]=='CrRendererMain'],
  'JS':[(x[1],x[2])for x in main if x[0] in ('FunctionCall','v8.callFunction') and x[4]=='CrRendererMain'],
  'layoutPaint':[(x[1],x[2])for x in main if x[0] in ('UpdateLayoutTree','Layout','PrePaint','Paint') and x[4]=='CrRendererMain'],
  'commitWait':[(x[1],x[2])for x in main if x[0]=='LayerTreeHost::WaitForCommitCompletion' and x[4]=='CrRendererMain'],
  'compositorRaster':[(x[1],x[2])for x in main if x[0]=='RasterTask'],
  'vizDraw':[(x[1],x[2])for x in main if x[0]=='Display::DrawAndSwap'],
  'workerTileGray':[(x[1],x[2])for x in sp if x[0]=='q240:tile-gray'],
  'workerTileBitmap':[(x[1],x[2])for x in sp if x[0]=='q240:tile-bitmap'],
  'tileLoaderElapsed':[(x[1],x[2])for x in sp if x[0]=='q240:tile-loader'],
  'packageElapsed':[(x[1],x[2])for x in sp if x[0]=='q240:package-prepare'],
  'snapshotIOElapsed':[(x[1],x[2])for x in sp if x[0]=='q240:snapshot-io-sha-gzip'],
  'rollupIOElapsed':[(x[1],x[2])for x in sp if x[0]=='q240:rollup-io-sha-gzip'],
 }
 spans={k:{'unionMs':union(v,a,b),'maxSpanMs':max((y-x for x,y in v if y>a and x<b),default=0),'longestOutputGapOverlapMs':union(v,*out['longest'])}for k,v in groups.items()}
 # FrameReporter may fork the same BeginFrame sequence; count unique frame keys
 # and do not call a dropped fork a dropped output if that sequence presented.
 frameGroups=collections.defaultdict(list)
 for row in trace['pipeline']:
  if a<=row[0]<=b and row[3] is not None:frameGroups[tuple(row[1:4])].append(row)
 internal=collections.Counter()
 for rows in frameGroups.values():
  states={r[4]for r in rows}
  if 'STATE_PRESENTED_ALL'in states or 'STATE_PRESENTED_PARTIAL'in states:internal['presented']+=1
  elif 'STATE_DROPPED'in states and any(r[5]for r in rows):internal['droppedAffectsSmoothness']+=1
  elif 'STATE_NO_UPDATE_DESIRED'in states:internal['noUpdateDesired']+=1
  else:internal['other']+=1
 # Use actual 60Hz BeginFrame median interval, not a guessed physical display.
 bt=sorted(set(x[0]for x in trace['begins']if a<=x[0]<=b));period=statistics.median([y-x for x,y in zip(bt,bt[1:])])if len(bt)>1 else 1000/60
 missed=sum(max(0,round(x/period)-1)for x in rg)
 # map render -> first software output at/after end. Output is a proxy only.
 renders=groups['globe']+groups['workerCommit'];rend=sorted(y for x,y in renders if a<=y<=b);outputs=sorted(trace['outputs']);lat=[];used=[]
 for y in rend:
  q=next((x for x in outputs if x>=y),None)
  if q is not None:lat.append(q-y);used.append(q)
 inputToOutput=[]
 for x in inp:
  event=x['t']-t0
  nextRender=next((y for z,y in sorted(renders)if z>=event),None)
  if nextRender is not None:
   q=next((v for v in outputs if v>=nextRender),None)
   if q is not None:inputToOutput.append(q-(x['eventTime']-t0))
 end=o['end'];rest=o['restored'];restRel=rest-t0
 restoreSpans={k:union(v,b,restRel) for k,v in groups.items()}
 fullSamples=[x['now']-t0 for x in o['frames'] if x['now']-t0>=b and x['quality']=='settled' and x['coverage']>=.999 and x['status']=='ready']
 n0=run['initial']['globe']['decode'];n1=run['after']['globe']['decode']
 pw0=run['initial']['globe'].get('previewWorker',{});pw1=run['after']['globe'].get('previewWorker',{})
 pDelta={k:pw1.get(k,0)-pw0.get(k,0)for k in ('starts','submitted','painted','discarded','fallback','timeouts','terminated','syncs','copyBytes','finalSubmitted','finalReady','finalPainted','finalCanceled','finalFallback','promotionCapRejects','promotionCanceled','gatedFinals','demandReceived','demandAccepted','demandRejected','demandResumed','demandMissing','demandWaitMs')}
 workframes=[x for x in observedFrames if x.get('renderer')=='worker'];mainframes=[x for x in observedFrames if x.get('renderer')!='worker']
 mainRenderWork=union(groups['globe']+groups['workerCommit']+groups['mirrorCopy']+groups['finalCommit']+groups['demandApply'],a,b)
 postMain=union(groups['globe']+groups['workerCommit']+groups['mirrorCopy']+groups['finalCommit']+groups['demandApply'],b,restRel)
 finalFrames=[x for i,x in enumerate(o['frames']) if i and x['serial']!=o['frames'][i-1]['serial'] and x.get('renderer')=='worker-final']
 finalAfterUp=[x for x in finalFrames if x['now']>=b+t0]
 demandDelta={k:pw1.get('demandStats',{}).get(k,0)-pw0.get('demandStats',{}).get(k,0)for k in ('accepted','loadsPlanned','allReady','deadline','canceled','rejected','resume')}
 realFineRequests=[x[0]-b for x in trace['tileRequests']if a<=x[0]<=restRel and '/detail-fine/'in x[1]]
 realCoarseRequests=[x[0]-b for x in trace['tileRequests']if a<=x[0]<=restRel and '/detail/'in x[1]]
 demandRasterAfterApply=[x for x in groups['previewWorkerRaster']if any(y<=x[0]<=restRel for _,y in groups['demandApply'])]

 # All newly painted serials during chart change must carry matching model
 # instant (a stale previously painted frame may remain visible until next paint).
 instantChecks=[x for x in observedFrames if x.get('solarInstant') and x.get('staticFrame')]
 instantMismatch=[];staleCommitCount=0;waitingPreviousFrameCount=0
 for x in instantChecks:
  if x['solarInstant']==x['staticFrame']:continue
  name='q252:final-commit' if x.get('renderer')=='worker-final' else 'q246:worker-commit' if x.get('renderer')=='worker' else 'q240:globe-total'
  paintEnds=[v['start']+v['duration']for v in o['measures']if v['name']==name and v['start']+v['duration']<=x['now']+.2]
  stateEnds=[v['start']+v['duration']for v in o['measures']if v['name']=='q240:render-state' and v['start']+v['duration']<=x['now']+.2]
  pe=max(paintEnds,default=None);se=max(stateEnds,default=None)
  # Observer samples after draw and app state update; old completed canvas can
  # legitimately persist until next complete image. Only classify a stale
  # COMMIT if that paint ended after the new state render.
  waiting=pe is not None and se is not None and pe<se
  instantMismatch.append({'sample':x['now'],'renderer':x.get('renderer'),'solar':x['solarInstant'],'state':x['staticFrame'],'paintEnd':pe,'stateEnd':se,'oldVisibleAwaitingNew':waiting})
  if waiting:waitingPreviousFrameCount+=1
  else:staleCommitCount+=1

 return {'active':[a,b],'activeMs':b-a,'mainRenderWorkMs':mainRenderWork,'workerDelta':pDelta,'demandDelta':demandDelta,'demandPeakBytes':pw1.get('demandPeakBytes',0),'fineRequestMsFromUp':realFineRequests,'coarseRequestMsFromUp':realCoarseRequests,'demandRasterAfterApply':demandRasterAfterApply,'postUpMainRenderWorkMs':postMain,'restoreOutputGap':gap(b,restRel,trace['outputs']),'settledExplicitRendererBytes':sum(run['after']['globe'][k] for k in ('geometryBytes','imageDataBytes','canvasBytes'))+pw1.get('extraBytes',0)+pw1.get('promotionHeldBytes',0),'finalObservedFrames':len(finalAfterUp),'finalObserved':finalAfterUp,'promotionHeldPeakBytes':pw1.get('promotionPeakHeld',0),'finalPeakExplicitBytes':pw1.get('finalPeakExplicitBytes',0),'workerObservedFrames':len(workframes),'mainObservedFrames':len(mainframes),'workerLatency':stat([x['workerLatency']for x in workframes]),'workerMirrorPeakBytes':pw1.get('peakMirrorBytes',0),'workerExtraPeakBytes':pw1.get('peakExplicitBytes',0),'workerExtraConservativePeakBytes':pw1.get('peakExplicitBytes',0)+pw1.get('peakMirrorBytes',0),'workerRemoteAfter':pw1.get('remote',{}),'instantParity':staleCommitCount==0,'instantParityCount':len(instantChecks),'instantMismatches':instantMismatch,'staleCommitCount':staleCommitCount,'waitingPreviousFrameCount':waitingPreviousFrameCount,'inputMoves':len(inp),'inputDelay':stat([max(0,x['t']-x['eventTime'])for x in inp]),'raf':rgap,'rafExecution':execRaf,'inputArrivalGap':inputGap,'injectedEventGap':eventGap,'inputsDuringLongestOutputGap':worstInputCount,'inputToNextMapOutputProxy':stat(inputToOutput),'rafMissedSlots':missed,'beginFramePeriodMs':period,'mapObserved':drawgap,'observedRasterMsPer100kPixels':normalizedRaster,'previewEdge':previewEdge,'output':out,'reporter':dict(internal),'mapRenderCount':len(rend),'mapOutputDistinct':len(set(used)),'renderToOutput':stat(lat),'spans':spans,'restoreSpans':restoreSpans,'firstReadySampleMsFromUp':min(fullSamples)-b if fullSamples else None,'restoredMsFromMark':rest-end,'restoredMsFromUp':rest-(ups[-1]['t']if ups else end),'decodeDelta':n1['finished']-n0['finished'],'workerCoarseDelta':n1['workerCoarse']-n0['workerCoarse'],'workerFineDelta':n1['workerFine']-n0['workerFine'],'tileHTTP':sum('/detail/'in x['rel']or '/detail-fine/'in x['rel'] for x in run['network']),'packageChunkHTTP':sum(x['rel'].startswith('shared-chunks/')for x in run['network']),'longtasks':len([x for x in o['longtasks']if x['start']+x['duration']>=a+t0 and x['start']<=b+t0])}
def build(work,output):
 datasets=[json.load(open(work/'results.json'))]
 
 runs=[];oracles=[]
 for r in [x for d in datasets for x in d['results']]:
  if r['scenario']=='oracle':oracles.append(r);continue
  raw=(work/r['tracePath']).read_bytes();trace=select_trace(json.loads(gzip.decompress(raw)));met=metrics(r,trace)
  r={**r,'traceSha256':hashlib.sha256(raw).hexdigest(),'traceRawCompressedBytes':len(raw),'trace':trace,'metrics':met}
  runs.append(r)
 # Split by width to keep every archive file <900KB. Exact selected trace events
 # and page rAF samples sufficient for independent metric replay, raw CDP trace
 # reproduced locally with run.sh (not committed).
 for mode,width in sorted({(r['mode'],r['width'])for r in runs}):
  group=[r for r in runs if r['width']==width and r['mode']==mode];p=output/('trace-'+mode+'-'+str(width)+'.json.gz');b=gzip.compress(json.dumps(group,separators=(',',':'),ensure_ascii=False).encode(),mtime=0);assert len(b)<900000,(width,len(b));p.write_bytes(b)
 result={'checks':sum(d['checks']for d in datasets),'requests':sum(d['requests']for d in datasets),'bytes':sum(d['bytes']for d in datasets),'denied':sum(d['denied']for d in datasets),'complete':all(d.get('complete',False)for d in datasets),'oracles':oracles,'summary':[{'width':r['width'],'scenario':r['scenario'],'rep':r['rep'],'mode':r['mode'],'metrics':r['metrics']}for r in runs]}
 (output/'summary.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
if __name__=='__main__':build(P(sys.argv[1]),P(sys.argv[2]))
