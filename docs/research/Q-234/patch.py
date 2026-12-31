#!/usr/bin/env python3
"""Q234 patch on exact Q228 stage. Same pixel math, immutable data, bounded memory."""
from pathlib import Path as P
import shutil,json,importlib.util,argparse
H=P(__file__).resolve().parent
def mod(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
q228=mod('q228',H.parent/'Q-228/integrate.py')
q210=q228.q210;sha=q210.sha;pack=q210.pack;read=q210.read;req=q210.req
def one(t,a,b):
 req(t.count(a)==1,'Q234 patch anchor '+a[:120]);return t.replace(a,b)
def patch_edition(stage,candidate):
 p=stage/'src/globe.js';t=p.read_text()
 # Cumulative scalar counters shared by both branches: no list of old buffers/frames.
 t=one(t," function geometry(w,h,r,b,preview){", """ let shapeKey='';const allocation={geometryAllocations:0,geometryBytesAllocated:0,imageAllocations:0,imageBytesAllocated:0,canvasResizes:0,shapeReuses:0,geometryCalls:0,geometryHits:0,trimCalls:0,parkCalls:0};
 function geometry(w,h,r,b,preview){allocation.geometryCalls++;""")
 t=one(t,"if(key===geoKey)return;geoKey=key;", "if(key===geoKey){allocation.geometryHits++;return;}geoKey=key;")
 t=one(t,"geom={capacity:n,idx:new Int32Array(n)","allocation.geometryAllocations++;allocation.geometryBytesAllocated+=n*32;geom={capacity:n,idx:new Int32Array(n)")
 t=one(t,"if(!buffer||buffer.width!==w||buffer.height!==h)buffer=ctx.createImageData(w,h);", "if(!buffer||buffer.width!==w||buffer.height!==h){allocation.imageAllocations++;allocation.imageBytesAllocated+=w*h*4;buffer=ctx.createImageData(w,h);}")
 t=one(t,"if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h;}", "if(canvas.width!==w||canvas.height!==h){allocation.canvasResizes++;canvas.width=w;canvas.height=h;}")
 t=one(t,"coarseCache.trimUnused(2);fineCache.trimUnused(2);}},1200)", "allocation.trimCalls++;coarseCache.trimUnused(2);fineCache.trimUnused(2);}},1200)")
 t=one(t,"parked=true;geom=null;buffer=null;geoKey='';", "parked=true;allocation.parkCalls++;geom=null;buffer=null;geoKey='';shapeKey='';")
 t=one(t,"decode:fineLoader.stats(),canvas:", "decode:fineLoader.stats(),allocation:{...allocation},canvas:")
 if candidate:
  # No new arrays: exact tilt-only update of projection coordinates reuses disk alpha,
  # normals/rim/index calculated from unchanged width/height/radius. Recompute double
  # x,y,z from the original expressions, never from rounded Float32 normals.
  t=one(t,"const n=w*h;","const n=w*h,shape=[w,h,r].join(','),sameShape=!!geom&&!!buffer&&shape===shapeKey&&geom.capacity>=n&&(preview||n>=geom.capacity/3.5);shapeKey=shape;if(sameShape)allocation.shapeReuses++;")
  t=one(t,"else buffer.data.fill(0);","else if(!sameShape)buffer.data.fill(0);")
  t=one(t,"i=start+xx-first,j=start+(w-1-xx)-first,rimv=Math.pow(1-z,3.8),alpha=clamp((1-Math.sqrt(rr))*r*255,0,255);\n   idx[i]=(yy*w+xx)*4;vs[i]=.5-lat/Math.PI;rows[i]=clamp(Math.floor(vs[i]*mh),0,mh-1)*mw;us[i]=(.5+a)*mw;\n   nx[i]=x;ny[i]=y;nz[i]=z;rim[i]=rimv;buffer.data[idx[i]+3]=alpha;", """i=start+xx-first,j=start+(w-1-xx)-first;
   vs[i]=.5-lat/Math.PI;rows[i]=clamp(Math.floor(vs[i]*mh),0,mh-1)*mw;us[i]=(.5+a)*mw;
   if(!sameShape){const rimv=Math.pow(1-z,3.8),alpha=clamp((1-Math.sqrt(rr))*r*255,0,255);idx[i]=(yy*w+xx)*4;nx[i]=x;ny[i]=y;nz[i]=z;rim[i]=rimv;buffer.data[idx[i]+3]=alpha;}""")
  t=one(t,"if(symmetric&&j!==i){idx[j]=(yy*w+w-1-xx)*4;vs[j]=vs[i];rows[j]=rows[i];us[j]=(.5-a)*mw;\n    nx[j]=-x;ny[j]=y;nz[j]=z;rim[j]=rimv;buffer.data[idx[j]+3]=alpha;}","""if(symmetric&&j!==i){vs[j]=vs[i];rows[j]=rows[i];us[j]=(.5-a)*mw;
    if(!sameShape){idx[j]=(yy*w+w-1-xx)*4;nx[j]=-x;ny[j]=y;nz[j]=z;rim[j]=rim[i];buffer.data[idx[j]+3]=buffer.data[idx[i]+3];}}""")
  # 3 s quiet grace only on visible canvas; park still releases after 1.2 s.
  t=one(t,"allocation.trimCalls++;coarseCache.trimUnused(2);fineCache.trimUnused(2);}},1200)","allocation.trimCalls++;coarseCache.trimUnused(2);fineCache.trimUnused(2);}},3000)")
  t=one(t,"if(moving)wakeCaches();","if(moving)wakeCaches();fineLoader.setMotion(moving);")
  t=one(t,"parked=true;allocation.parkCalls++;", "parked=true;fineLoader.setMotion(false);allocation.parkCalls++;")
  # exact, nonnegative floor; reuse positive incidence once without arithmetic reassociation
  t=one(t,"fy=v-Math.floor(v),","fy=v-(v|0),")
  t=one(t,"const incidence=nx[i]*sx+ny[i]*sy+nz[i]*sz,illum=Math.sqrt(Math.max(0,incidence)),","const incidence=nx[i]*sx+ny[i]*sy+nz[i]*sz,positiveIncidence=Math.max(0,incidence),illum=Math.sqrt(positiveIncidence),")
  t=one(t,".06+.42*Math.max(0,incidence)",".06+.42*positiveIncidence")
 p.write_text(t)
 p=stage/'src/detail-lod.js';t=p.read_text()
 # Both branches expose decode counters; no measured timestamp retained per tile.
 t=one(t,"const scheduler=createScheduler(2);","const scheduler=createScheduler(2);const decodeProfile={workerCoarse:0,workerFine:0,mainCoarse:0,mainFine:0,finished:0,decodeMs:0,staleSkipped:0};")
 t=one(t,"decodeMode='worker';","decodeMode='worker';decodeProfile.workerFine++;")
 t=one(t,"decodeMode='fallback';return decodeOnMain(blob,FINE_LEVEL.tileSize);","decodeMode='fallback';decodeProfile.mainFine++;return decodeOnMain(blob,FINE_LEVEL.tileSize);")
 t=one(t,"return {load:id=>scheduler.run(()=>fine(id)),coarse:url=>scheduler.run(async()=>decodeOnMain(await globeBlobs.get(url),DETAIL_LEVEL.tileSize)),get mode(){return decodeMode;},stats:scheduler.stats};", """async function measured(work){const t=performance.now();try{return await work();}finally{decodeProfile.finished++;decodeProfile.decodeMs+=performance.now()-t;}}
 return {load:id=>scheduler.run(()=>measured(()=>fine(id))),coarse:url=>scheduler.run(()=>measured(async()=>{decodeProfile.mainCoarse++;return decodeOnMain(await globeBlobs.get(url),DETAIL_LEVEL.tileSize)})),get mode(){return decodeMode;},stats:()=>({...scheduler.stats(),...decodeProfile})};""")
 if candidate:
  # latest demand before deferred work, not an error: already-started immutable
  # compressed fetch/decode may finish, active tasks never exceed original 2.
  t=one(t,"Promise.resolve().then(()=>load(id)).then(data=>{","Promise.resolve().then(()=>load(id,()=>desired.has(id))).then(data=>{")
  t=one(t,"}).catch(()=>{tiles[id]=null;e.status='error';}).finally(()=>{","}).catch(err=>{tiles[id]=null;e.status=err?.code==='tile-stale'?'new':'error';}).finally(()=>{")
  t=one(t,"const scheduler=createScheduler(2);","const scheduler=createMotionScheduler();")
  t=one(t," async function fine(id){\n  const url=new URL(fineTileURL(id),document.baseURI).href,blob=await globeBlobs.get(url),w=workerOrNull();", " async function tile(url,coarse){\n  url=new URL(url,document.baseURI).href;const blob=await globeBlobs.get(url),w=workerOrNull();")
  t=one(t,"decodeMode='worker';decodeProfile.workerFine++;","decodeMode='worker';decodeProfile[coarse?'workerCoarse':'workerFine']++;")
  t=one(t,"decodeMode='fallback';decodeProfile.mainFine++;return decodeOnMain(blob,FINE_LEVEL.tileSize);","decodeMode='fallback';decodeProfile[coarse?'mainCoarse':'mainFine']++;return decodeOnMain(blob,FINE_LEVEL.tileSize);")
  t=one(t,"return {load:id=>scheduler.run(()=>measured(()=>fine(id))),coarse:url=>scheduler.run(()=>measured(async()=>{decodeProfile.mainCoarse++;return decodeOnMain(await globeBlobs.get(url),DETAIL_LEVEL.tileSize)})),get mode(){return decodeMode;},stats:()=>({...scheduler.stats(),...decodeProfile})};", """async function loadWanted(url,coarse,wanted){if(wanted&&!wanted()){decodeProfile.staleSkipped++;const e=Error('Superseded tile demand');e.code='tile-stale';throw e;}return measured(()=>tile(url,coarse));}
 return {load:(id,wanted)=>scheduler.run(()=>loadWanted(fineTileURL(id),false,wanted),1),coarse:(url,wanted)=>scheduler.run(()=>loadWanted(url,true,wanted),0),setMotion:scheduler.setMotion,get mode(){return decodeMode;},stats:()=>({...scheduler.stats(),...decodeProfile})};""")
  t=one(t,"export function createFineLoader(){", """// Two stationary jobs; at most one new decode while moving. Running tasks
 // finish normally, queued coarse fallback precedes queued fine detail.
 export function createMotionScheduler(){let active=0,peak=0,moving=false,seq=0,startedMoving=0,peakQueued=0;const queue=[];
 function pump(){while(active<(moving?1:2)&&queue.length){queue.sort((a,b)=>a.priority-b.priority||a.seq-b.seq);const q=queue.shift();active++;peak=Math.max(peak,active);if(moving)startedMoving++;Promise.resolve().then(q.work).then(q.ok,q.no).finally(()=>{active--;pump()})}}
 return {run(work,priority=1){if(queue.length>=8)throw Error('Decode queue budget');return new Promise((ok,no)=>{queue.push({work,priority,seq:++seq,ok,no});peakQueued=Math.max(peakQueued,queue.length);pump()})},setMotion(v){if(moving===!!v)return;moving=!!v;pump();},stats:()=>({active,queued:queue.length,peak,limit:2,moving,startedMoving,peakQueued})};
 }
 export function createFineLoader(){""")
  # coarse load wrapper forwards same desired predicate
  g=stage/'src/globe.js';s=g.read_text();s=one(s,"load:i=>fineLoader.coarse(","load:(i,wanted)=>fineLoader.coarse(")
  # URL string expression ends in .webp'
  import re
  m=re.search(r"load:\(i,wanted\)=>fineLoader\.coarse\(([^\n]+?\.webp')\),onChange:",s);req(m,'coarse wanted anchor')
  s=one(s,m.group(0),"load:(i,wanted)=>fineLoader.coarse("+m.group(1)+",wanted),onChange:");g.write_text(s)
 p.write_text(t)
def convert(src,dest,candidate):
 p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
 for old in p['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink();patch_edition(t,candidate)
  d['files']=q210.inv(t);d['researchSourceSha256']['Q-234/patch.py']=sha((H/'patch.py').read_bytes());b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
 a=[ids[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,ds,inv=q210.validate_store(dest)
 return {'ids':ids,'pointer':read(dest/'active.json'),'descriptor':ds[0],'bytes':sum(x.stat().st_size for x in dest.rglob('*') if x.is_file()),'files':len(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);a.add_argument('--baseline',action='store_true');x=a.parse_args();print(json.dumps(convert(x.source,x.dest,not x.baseline),indent=2))
