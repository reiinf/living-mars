#!/usr/bin/env python3
"""Apply Q223 to a disposable Q217 persistent frame; no physics or live writes."""
from pathlib import Path as P
import argparse,sys,importlib.util,shutil,json,re
H=P(__file__).resolve().parent
s=importlib.util.spec_from_file_location('q217',H.parent/'Q-217/patch.py');q217=importlib.util.module_from_spec(s);s.loader.exec_module(q217)
q210=q217.q210;pack=q210.pack;sha=q210.sha;req=q210.req;read=q210.read

def one(s,a,b):
 req(s.count(a)==1,'Q223 patch anchor '+a[:120]);return s.replace(a,b)
def region(s,a,b,value):
 i=s.index(a);j=s.index(b,i);return s[:i]+value+s[j:]

def patch_edition(stage):
 src=stage/'src';shutil.copyfile(H/'resource-cache.mjs',src/'resource-cache.mjs')
 # Fine worker remains the original 1536² grayscale decode; compressed bytes come
 # from one trusted same-origin pool instead of the worker issuing duplicate HTTP.
 p=src/'detail-worker.js';t=p.read_text();t=one(t,'const {id,url,size}=e.data??{};','const {id,url,size,blob}=e.data??{};')
 t=one(t,"const response=await fetch(target.href);if(!response.ok)throw Error('Плитка '+response.status);\n  bitmap=await createImageBitmap(await response.blob());", "if(!(blob instanceof Blob)||blob.size<1||blob.size>512*1024)throw Error('Размер сжатой плитки');\n  bitmap=await createImageBitmap(blob);")
 p.write_text(t)
 p=src/'detail-lod.js';t=p.read_text();t="import {globeBlobs,decodeImage,releaseImage,createScheduler} from './resource-cache.mjs';\n"+t
 # Same selection as Q217, additional soft warm budget only when stationary.
 t=one(t,'let desired=new Set(),queue=[],active=0,turn=0;','let desired=new Set(),queue=[],active=0,turn=0,warm=limit,evictions=0;')
 t=one(t,'while(loaded()>limit){','while(loaded()>Math.min(limit,desired.size+warm)){')
 t=one(t,"tiles[choice]=null;entries[choice].status='new';","tiles[choice]=null;entries[choice].status='new';evictions++;")
 t=one(t,'  entries,tiles,','  entries,tiles,trimUnused(keep=2){warm=keep;prune();},allowWarm(){warm=limit;},')
 t=one(t,'cached:loaded(),inflight:active,','cached:loaded(),inflight:active,evictions,warm,limit,')
 t=one(t,'async function decodeOnMain(url,size){\n const image=new Image();image.src=url;await image.decode();','async function decodeOnMain(blob,size){\n const image=await decodeImage(blob);')
 t=one(t,'}finally{canvas.width=canvas.height=1;}','}finally{canvas.width=canvas.height=1;releaseImage(image);}')
 t=one(t,'export function createFineLoader(){','export function createFineLoader(){\n const scheduler=createScheduler(2);')
 t=one(t," async function load(id){\n  const url=new URL(fineTileURL(id),document.baseURI).href,w=workerOrNull();", " async function fine(id){\n  const url=new URL(fineTileURL(id),document.baseURI).href,blob=await globeBlobs.get(url),w=workerOrNull();")
 t=one(t,'w.postMessage({id:seq,url,size:FINE_LEVEL.tileSize})','w.postMessage({id:seq,url,size:FINE_LEVEL.tileSize,blob})')
 t=one(t,'return decodeOnMain(url,FINE_LEVEL.tileSize);','return decodeOnMain(blob,FINE_LEVEL.tileSize);')
 t=one(t,'return {load,get mode(){return decodeMode;}};','return {load:id=>scheduler.run(()=>fine(id)),coarse:url=>scheduler.run(async()=>decodeOnMain(await globeBlobs.get(url),DETAIL_LEVEL.tileSize)),get mode(){return decodeMode;},stats:scheduler.stats};')
 p.write_text(t)
 p=src/'globe.js';t=p.read_text();t="import {registerResource} from './resource-cache.mjs';\n"+t
 t=one(t,'MAP_RADIUS_KM,FINE_LEVEL,fineBlend','MAP_RADIUS_KM,DETAIL_LEVEL,FINE_LEVEL,fineBlend')
 t=one(t,'const map=tc.getImageData(0,0,mw,mh).data;off.width=off.height=1;\n const base=new Uint8ClampedArray(map.length),tex=new Uint8ClampedArray(map.length);','let map=tc.getImageData(0,0,mw,mh).data;off.width=off.height=1;img.removeAttribute(\'src\');\n const base=new Uint8ClampedArray(map.length);let tex=base;')
 t=one(t,' // Reference tint sampled',' map=null;\n // Reference tint sampled')
 t=one(t,'function paintRegions(sites){tex.set(base);','function paintRegions(sites){if(tex===base)tex=new Uint8ClampedArray(base.length);tex.set(base);')
 t=one(t,'else tex.set(base);','else tex=base;')
 i=t.index(' function ensureHeight(){');j=t.index(' function pointAt(',i)
 old=t[i:j];a=old.index('   heightTex=new Uint8ClampedArray') if '   heightTex=new Uint8ClampedArray' in old else -1
 # Extract unchanged palette loop by exact anchors, perform only when elevation layer needs its pixels.
 start=old.index('heightTex=new Uint8ClampedArray');end=old.index("   heightStatus='ready'",start);body=old[start:end];body=body.replace('heightAt(grid,lat,lon)','heightAt(heightGrid,lat,lon)')
 t=t[:i]+''' function buildHeightTexture(){if(!heightGrid||heightTex)return;'''+body+''' }
 let heightTimer=0;
 function scheduleHeightRelease(){if(heightTimer)clearTimeout(heightTimer);heightTimer=setTimeout(()=>{heightTimer=0;if(mode!=='elevation')heightTex=null;},1200);}
 function ensureHeight(){
  if(heightStatus==='ready'){if(mode==='elevation')buildHeightTexture();return;}
  if(heightStatus!=='new')return;heightStatus='loading';onHeight(heightStatus);
  fetchHeight().then(grid=>{heightGrid=grid;if(mode==='elevation')buildHeightTexture();heightStatus='ready';onHeight(heightStatus);dirty=true;request();notifyProbe();
  }).catch(()=>{heightStatus='error';onHeight(heightStatus);dirty=true;request();notifyProbe();});
 }
'''+t[j:]
 t=one(t,"const relief=Array.from({length:8},()=>({status:'new',data:null}));let detailStatus='',lastScale='';", "let detailStatus='',lastScale='';")
 # Preserve actual immutable shared-asset URL generated by Q210.
 m=re.search(r"image\.src=('(?:\.\./|\./)[^']+/detail/'\+Math\.floor\(i/4\)\+'-'\+\(i%4\)\+'\.webp');",t);req(m,'coarse URL anchor');url=m.group(1)
 t=one(t,'const fineLoader=createFineLoader(),fineCache=createDetailCache({load:fineLoader.load,onChange:()=>{dirty=true;request();}});',f'''const fineLoader=createFineLoader(),fineCache=createDetailCache({{load:fineLoader.load,onChange:()=>{{dirty=true;request();}}}}),
  coarseCache=createDetailCache({{level:DETAIL_LEVEL,limit:8,load:i=>fineLoader.coarse({url}),onChange:()=>{{dirty=true;request();}}}});
 let lastCoarseNeeded=new Uint8Array(8),lastFineNeeded=new Uint32Array(32),trimTimer=0,parkTimer=0,parked=false;
 function trimLater(){{if(trimTimer||spin||continuousPreview())return;trimTimer=setTimeout(()=>{{trimTimer=0;if(!spin&&!previewAt(performance.now())){{coarseCache.trimUnused(2);fineCache.trimUnused(2);}}}},1200)}}
 function wakeCaches(){{coarseCache.allowWarm();fineCache.allowWarm();if(trimTimer){{clearTimeout(trimTimer);trimTimer=0;}}}}
 function parkLater(){{if(parkTimer)return;parkTimer=setTimeout(()=>{{parkTimer=0;if(canDraw())return;parked=true;geom=null;buffer=null;geoKey='';canvas.width=canvas.height=1;lastCoarseNeeded=new Uint8Array(8);lastFineNeeded=new Uint32Array(32);coarseCache.update(lastCoarseNeeded);fineCache.update(lastFineNeeded);coarseCache.trimUnused(2);fineCache.trimUnused(2);if(mode!=='elevation')heightTex=null;dirty=true;}},1200)}}
 registerResource('globe',()=>{{const c=coarseCache.summary(lastCoarseNeeded),f=fineCache.summary(lastFineNeeded);return {{parked,baseBytes:base.byteLength,overlayBytes:tex===base?0:tex.byteLength,heightGridBytes:heightGrid?.byteLength||0,heightTextureBytes:heightTex?.byteLength||0,geometryBytes:Object.values(geom||{{}}).reduce((n,v)=>n+(ArrayBuffer.isView(v)?v.byteLength:0),0),imageDataBytes:buffer?.data.byteLength||0,canvasBytes:canvas.width*canvas.height*4,coarse:c,fine:f,decode:fineLoader.stats(),canvas:[canvas.width,canvas.height]}}}});''')
 t=region(t,' function loadRelief(i){',' function setSpin(next){','')
 t=one(t,'function setLayer(next){if(![\'world\',\'elevation\',\'environment\',\'thermal\'].includes(next)||mode===next)return;mode=next;if(mode===\'elevation\')ensureHeight();dirty=true;request();}', "function setLayer(next){if(!['world','elevation','environment','thermal'].includes(next)||mode===next)return;mode=next;if(mode==='elevation'){if(heightTimer)clearTimeout(heightTimer);heightTimer=0;ensureHeight();}else scheduleHeightRelease();dirty=true;request();}")
 t=one(t,'function draw(frameTime){raf=0;if(!canDraw()){prev=0;return;}','function draw(frameTime){raf=0;if(!canDraw()){prev=0;parkLater();return;}if(parked){parked=false;dirty=true;wakeCaches();}')
 t=one(t,"if(quality!==lastQuality)dirty=true;","if(quality!==lastQuality)dirty=true;if(moving)wakeCaches();")
 t=one(t,'detailData=relief.map(t=>t.data),fineData=fineCache.tiles','detailData=coarseCache.tiles,fineData=fineCache.tiles')
 # Same geometric need mask; do not make a visible tile disappear on idle trim.
 t=region(t,' let pending=false,missing=false,ready=0;',' const fineStats=', ''' lastCoarseNeeded=needed;lastFineNeeded=fineNeeded;
 const coarseStats=coarseCache.update(needed),pending=coarseStats.loading>0,missing=coarseStats.failed>0,ready=coarseStats.ready;
''')
 t=one(t,'ensureQualityReturn();\n if(spin||goal||dirty)request();}', 'ensureQualityReturn();trimLater();\n if(spin||goal||dirty)request();}')
 t=one(t,'new IntersectionObserver(es=>{visible=!!es[0]?.isIntersecting;prev=0;if(visible)resize();}).observe(canvas);','new IntersectionObserver(es=>{visible=!!es[0]?.isIntersecting;prev=0;if(visible){if(parkTimer)clearTimeout(parkTimer);parkTimer=0;resize();}else parkLater();}).observe(canvas);')
 t=one(t,'prev=0;if(document.hidden)releaseAbandonedPointers();else resize();','prev=0;if(document.hidden){releaseAbandonedPointers();parkLater();}else{if(parkTimer)clearTimeout(parkTimer);parkTimer=0;resize();}')
 p.write_text(t)
 # Atlas: 2 exact decoded entries, latest-only queued decode, bounded immutable bytes.
 p=src/'regional-atlas.js';t=p.read_text();t="import {atlasBlobs,createAtlasCache,decodeBitmap,releaseImage,dimensions,registerResource} from './resource-cache.mjs';\n"+t
 t=one(t,'const assets=new Map(),text=', 'let parked=false,parkTimer=0;const text=')
 t=region(t,' const image=url=>',' function getManifest(){','')
 i=t.index(' function payload(a,kind){');j=t.index(' function controls(){',i);old=t[i:j];match=re.search(r"base=('(?:\.\./|\./)[^']+/regional-atlas/'\+a.id);",old);req(match,'atlas URL anchor');base=match.group(1)
 t=t[:i]+f''' const assets=createAtlasCache({{load:async(key,{{a,kind}})=>{{
  const local=kind==='relief',base={base};
  let grid=null;if(local){{const raw=await atlasBlobs.get(base+'-mola.bin'),b=await raw.arrayBuffer();if(b.byteLength!==a.gridSize**2*2)throw Error('size');const view=new DataView(b);grid=Int16Array.from({{length:a.gridSize**2}},(_,i)=>view.getInt16(i*2,true));}}
  const pic=await decodeBitmap(await atlasBlobs.get(base+(local?'-mola.webp':'-viking.webp'))),n=local?a.imageSize:a.overviewSize,[w,h]=dimensions(pic);
  if(w!==n||h!==n){{releaseImage(pic);throw Error('image size')}}return {{pic,grid}};
 }},dispose:p=>releaseImage(p.pic)}});
 function payload(a,kind){{return assets.get(a.id+':'+kind,{{a,kind}});}}
 registerResource('atlas',()=>({{...assets.stats(),parked,canvasBytes:cn.width*cn.height*4,canvas:[cn.width,cn.height],state}}));
'''+t[j:]
 t=one(t,'controls();const b=mapBounds(),v=atlasView(camera);if(!ctx)return;','controls();const b=mapBounds(),v=atlasView(camera);if(!ctx||parked)return;')
 t=one(t,'const pic=data.pic;ctx.drawImage(pic,v.left*pic.naturalWidth,v.top*pic.naturalHeight,v.span*pic.naturalWidth,v.span*pic.naturalHeight,0,0,w,w);','const pic=data.pic,[pw,ph]=dimensions(pic);ctx.drawImage(pic,v.left*pw,v.top*ph,v.span*pw,v.span*ph,0,0,w,w);')
 t=one(t,'const m=await getManifest(),a=m.sites[index],kind=mode,p=await payload(a,kind);if(token!==rev)return;','const m=await getManifest();if(token!==rev)return;const a=m.sites[index],kind=mode,p=await payload(a,kind);if(token!==rev)return;')
 t=one(t,"if('IntersectionObserver'in window){const o=", "if('IntersectionObserver'in window){new IntersectionObserver(es=>{if(es[0]?.isIntersecting){if(parkTimer)clearTimeout(parkTimer);parkTimer=0;if(parked){parked=false;paint();}}else if(!parkTimer){parkTimer=setTimeout(()=>{parkTimer=0;parked=true;cn.width=cn.height=1;},1200);}}, {rootMargin:'150px'}).observe(cn);}\n if('IntersectionObserver'in window){const o=")
 p.write_text(t)
 # CTX: immutable compressed LRU, original exact bitmap/viewport and existing
 # visible tile cache; clear decoded base/art/canvas on modal close.
 p=src/'context-viewer.js';t=p.read_text();t="import {contextBlobs,decodeBitmap,decodeImage,releaseImage,dimensions,registerResource} from './resource-cache.mjs';\n"+t
 t=one(t,'function bitmapClose(bitmap){try{bitmap?.close?.();}catch{}}','function bitmapClose(bitmap){releaseImage(bitmap)}')
 t=one(t,"if(!enabled){cancel();status='off';onChange();return true;}","if(!enabled){cancel();bitmapClose(bitmap);bitmap=null;status='off';onChange();return true;}")
 t=region(t,'async function loadScenarioBitmap(signal){','/** Local bounded tile store;','''async function loadScenarioBitmap(signal){
 const blob=await contextBlobs.get(CONTEXT_SCENARIO_ART.src,signal);if(signal.aborted)throw abortError();const bitmap=await decodeBitmap(blob);if(signal.aborted){bitmapClose(bitmap);throw abortError();}
 const [w,h]=dimensions(bitmap);if(w!==h||w<512||w>2048){bitmapClose(bitmap);throw Error('Размер художественной карты');}return bitmap;
}
''')
 t=region(t,'async function loadBitmap(tile,signal){','function drawTile(','''async function loadBitmap(tile,signal){
 if(!tile.url)throw Error('Плитка за пределами карты');const blob=await contextBlobs.get(tile.url,signal);if(signal.aborted)throw abortError();const bitmap=await decodeBitmap(blob);if(signal.aborted){bitmapClose(bitmap);throw abortError();}
 const size=CONTEXT_TILE_SIZE+2*CONTEXT_GUTTER,[w,h]=dimensions(bitmap);if(w!==size||h!==size){bitmapClose(bitmap);throw Error('Размер плитки CTX');}return bitmap;
}
''')
 t=one(t,"basePromise=null,raf=0,scenarioPending=false;","basePromise=null,baseToken=0,raf=0,scenarioPending=false;")
 t=region(t,' function loadBase(){',' function diagnostics(',''' function loadBase(){
  if(baseReady||basePromise)return;baseError=false;const token=++baseToken;
  const p=contextBlobs.get(ELYSIUM_CTX.src).then(async blob=>{if(token!==baseToken||!opened)return;await decodeImage(blob,base);if(token!==baseToken||!opened)return;
   if(base.naturalWidth!==ELYSIUM_CTX.width||base.naturalHeight!==ELYSIUM_CTX.height)throw Error('Размер карты CTX');baseReady=true;
  }).catch(()=>{if(token===baseToken)baseError=true;}).finally(()=>{if(basePromise===p)basePromise=null;request();});basePromise=p;
 }
 registerResource('context',()=>{const a=scenario.get(),tile=store.summary(),[aw,ah]=a.bitmap?dimensions(a.bitmap):[0,0];return {opened,baseBytes:baseReady?base.naturalWidth*base.naturalHeight*4:0,basePending:!!basePromise,artBytes:aw*ah*4,tiles:tile,canvas:[canvas.width,canvas.height],canvasBytes:canvas.width*canvas.height*4};});
''')
 t=one(t,"close(){opened=false;scenarioPending=false;if(raf)", "close(){opened=false;scenarioPending=false;++baseToken;basePromise=null;baseReady=false;baseError=false;releaseImage(base);if(raf)")
 t=one(t,"ctx.clearRect(0,0,canvas.width,canvas.height);}canvas.dataset.ctxScenarioEnabled", "ctx.clearRect(0,0,canvas.width,canvas.height);canvas.width=canvas.height=1;}canvas.dataset.ctxScenarioEnabled")
 p.write_text(t)
 allow=read(stage/'module-allowlist.json');allow.append('resource-cache.mjs');(stage/'module-allowlist.json').write_bytes(pack(sorted(allow)))

def diagnostic_baseline(stage):
 # Read-only diagnostics over the ORIGINAL Q217 renderer and caches. No behavior changes.
 src=stage/'src';shutil.copyfile(H/'resource-cache.mjs',src/'resource-cache.mjs')
 p=src/'globe.js';t="import {registerResource} from './resource-cache.mjs';\n"+p.read_text()
 t=one(t,"const fineLoader=createFineLoader(),fineCache=createDetailCache({load:fineLoader.load,onChange:()=>{dirty=true;request();}});", """const fineLoader=createFineLoader(),fineCache=createDetailCache({load:fineLoader.load,onChange:()=>{dirty=true;request();}});
 let observeFine=new Uint32Array(32);
 registerResource('globe',()=>{const f=fineCache.summary(observeFine);return {parked:false,baseBytes:base.byteLength,overlayBytes:tex.byteLength,heightGridBytes:heightGrid?.byteLength||0,heightTextureBytes:heightTex?.byteLength||0,geometryBytes:Object.values(geom||{}).reduce((n,v)=>n+(ArrayBuffer.isView(v)?v.byteLength:0),0),imageDataBytes:buffer?.data.byteLength||0,canvasBytes:canvas.width*canvas.height*4,coarse:{cached:relief.filter(x=>x.data).length,bytes:relief.reduce((n,x)=>n+(x.data?.byteLength||0),0)},fine:f,canvas:[canvas.width,canvas.height]}});""")
 t=one(t,'const fineStats=fineCache.update(fineNeeded),','observeFine=fineNeeded;const fineStats=fineCache.update(fineNeeded),');p.write_text(t)
 p=src/'regional-atlas.js';t="import {registerResource} from './resource-cache.mjs';\n"+p.read_text();t=one(t,'const assets=new Map(),text=', "const assets=new Map(),decodedBytes=new Map();registerResource('atlas',()=>({count:decodedBytes.size,bytes:[...decodedBytes.values()].reduce((a,b)=>a+b,0),parked:false,canvas:[cn.width,cn.height],canvasBytes:cn.width*cn.height*4,state}));const text=")
 t=one(t,"if(pic.naturalWidth!==n||pic.naturalHeight!==n)throw Error('image size');return {pic,grid};", "if(pic.naturalWidth!==n||pic.naturalHeight!==n)throw Error('image size');decodedBytes.set(key,pic.naturalWidth*pic.naturalHeight*4+(grid?.byteLength||0));return {pic,grid};")
 t=one(t,'}).catch(e=>{assets.delete(key);throw e;});','}).catch(e=>{assets.delete(key);decodedBytes.delete(key);throw e;});');p.write_text(t)
 p=src/'context-viewer.js';t="import {registerResource,dimensions} from './resource-cache.mjs';\n"+p.read_text();t=one(t,"get(){return {enabled,status,bitmap:enabled&&status==='ready'?bitmap:null};}","get(){return {enabled,status,bitmap:enabled&&status==='ready'?bitmap:null,retainedBitmap:bitmap};}")
 t=one(t,' function diagnostics(view,'," registerResource('context',()=>{const a=scenario.get(),tile=store.summary(),[aw,ah]=a.retainedBitmap?dimensions(a.retainedBitmap):[0,0];return {opened,baseBytes:baseReady?base.naturalWidth*base.naturalHeight*4:0,basePending:!!basePromise,artBytes:aw*ah*4,tiles:tile,canvas:[canvas.width,canvas.height],canvasBytes:canvas.width*canvas.height*4};});\n function diagnostics(view,")
 p.write_text(t);allow=read(stage/'module-allowlist.json');allow.append('resource-cache.mjs');(stage/'module-allowlist.json').write_bytes(pack(sorted(allow)))

def convert(src,dest,candidate):
 ptr,ds,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
 for old in ptr['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink();q217.patch_edition(t,True);(patch_edition if candidate else diagnostic_baseline)(t)
  d['researchSourceSha256'].update({f'Q-211/{n}':sha((H.parent/'Q-211'/n).read_bytes()) for n in ('state-patch.py','q211-state.js')});d['researchSourceSha256']['Q-217/patch.py']=sha((H.parent/'Q-217/patch.py').read_bytes())
  for n in ('patch.py','resource-cache.mjs'):d['researchSourceSha256']['Q-223/'+n]=sha((H/n).read_bytes())
  d['files']=q210.inv(t);b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
 q217.shell_patch(dest,True);a=[ids[i] for i in ptr['retained']];(dest/'active.json').write_bytes(pack({'schema':ptr['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,_,inv=q210.validate_store(dest)
 return {'ids':ids,'bytes':sum(x.stat().st_size for x in dest.rglob('*') if x.is_file()),'files':len(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);a.add_argument('--baseline',action='store_true');x=a.parse_args();print(json.dumps(convert(x.source,x.dest,not x.baseline),indent=2))
