#!/usr/bin/env python3
"""Exact Q240 world moving-preview worker, one active latest-only request.
Worker module mechanically extracts reviewed Q240 raster math; settled stays original."""
from pathlib import Path as P
import shutil,json,importlib.util,argparse
H=P(__file__).resolve().parent
def mod(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
q240=mod('q240',H.parent/'Q-240/instrument.py');q210=q240.q210;sha=q210.sha;pack=q210.pack;read=q210.read;req=q210.req
def one(t,a,b):req(t.count(a)==1,'Q246 patch anchor '+a[:120]);return t.replace(a,b)
def extract(t,a,b):
 i=t.index(a);j=t.index(b,i);return t[i:j]
RETURN="return {pixels:buffer.data.slice().buffer,needed,fineNeeded,finePixels,fineRequestedPixels,detailWeight,fineWeight,sz,sinTilt,iz,pxImpact,pyImpact,diameterPx,impactVisible,centerImpactIncidence,scarPixels,geometryMs:geometryTime-began,rasterMs:rasterTime-geometryTime,memory:memory()};"
def raster_module(original):
 # Exact helper and geometry source extracted from actual Q240 globe, not a hand-rewritten renderer.
 helpers=extract(original,'export function sampleRelief(','export async function makeGlobe(')
 geometry=extract(original," let shapeKey='';const allocation=",' function canDraw()')
 body=extract(original,' geometry(w,h,r,tilt,preview);const geometryTime=performance.now();',' const rasterTime=performance.now();')
 body=one(body,"detailData=coarseCache.tiles,fineData=fineCache.tiles,source=heights?heightTex:thermal?base:tex;","detailData=coarse,fineData=fine,source=base;")
 body=one(body,"scar=scarLayer?impactPatch():null,","scar=scarLayer?impactPatch():null,")
 return """// Static presentation only; no fetch/solver. Exact extracted Q240 raster path.
import {clamp} from './static-constants.js';
import {surfaceLatitudePart,surfaceTemperature} from './solar.js';
import {THERMAL_LUT,thermalIndex,isothermInk} from './thermal-map.js';
import {IMPACT_SITE,FRACTURE_SITE,IMPACT_RIM_SIN,IMPACT_SUPPORT_ANGLE,impactFrame,impactPatch,sampleImpact,impactIncidence} from './impact.js';
import {FINE_LEVEL,fineBlend,sampleDetailLevel,blendRelief} from './detail-lod.js';
const R=Math.PI/180,T=Math.PI*2,DETAIL_TILE=1536;
"""+helpers+"""
export function createPreviewRaster(){
 let base=null,mw=0,mh=0,geom=null,buffer=null,geoKey='',scarBytes=0;
 const coarse=Array(8).fill(null),fine=Array(32).fill(null),ctx={createImageData(w,h){return {width:w,height:h,data:new Uint8ClampedArray(w*h*4)}}};
 const scarScratch=new Float64Array(5),scarSupport=Math.sin(IMPACT_SUPPORT_ANGLE)*1.01;
 function memory(){return {sourceBytes:base?.byteLength||0,tileBytes:[...coarse,...fine].reduce((n,x)=>n+(x?.byteLength||0),0),geometryBytes:Object.values(geom||{}).reduce((n,v)=>n+(ArrayBuffer.isView(v)?v.byteLength:0),0),imageBytes:buffer?.data.byteLength||0,scarBytes};}
 function sync(msg){if(msg.base){if(!(msg.base instanceof Uint8ClampedArray)||!Number.isInteger(msg.mw)||!Number.isInteger(msg.mh)||msg.base.byteLength!==msg.mw*msg.mh*4||msg.base.byteLength>16*1024*1024)throw Error('preview source bounds');base=msg.base;mw=msg.mw;mh=msg.mh;}
  for(const x of msg.changes||[]){const a=x.level===0?coarse:x.level===1?fine:null;if(!a||!Number.isInteger(x.id)||x.id<0||x.id>=a.length||x.data&&(!(x.data instanceof Uint8Array)||x.data.byteLength!==1536**2))throw Error('preview tile bounds');a[x.id]=x.data;}
  if(!base||coarse.filter(Boolean).length+fine.filter(Boolean).length>8)throw Error('preview mirror cap');return memory();}
"""+geometry+"""
 function render(input){
 const {w,h,width,height,screenR,r,tilt,yaw,zoom,sun,impactTint,trace}=input,preview=true,mode='world',meanTemp=null,thermalAmplitude=0,heightTex=null,tex=base;
 if(!base||![w,h,width,height,screenR,r,tilt,yaw,zoom,sun?.lat,sun?.lon].every(Number.isFinite)||!Number.isInteger(w)||!Number.isInteger(h)||w<1||h<1||Math.max(w,h)>600||zoom<=1.5||zoom>12.8)throw Error('preview geometry bounds');
 const began=performance.now();
"""+body+"""
 const rasterTime=performance.now();if(scar)scarBytes=scar.data.byteLength;
 if(trace){performance.measure('q246:worker-geometry',{start:began,end:geometryTime});performance.measure('q246:worker-raster',{start:geometryTime,end:rasterTime});}
 """+RETURN+"""
 }
 return {sync,render,memory};
}
if(typeof WorkerGlobalScope!=='undefined'&&self instanceof WorkerGlobalScope){const raster=createPreviewRaster();self.onmessage=e=>{const x=e.data||{};try{const memory=raster.sync(x);if(x.type==='sync'){self.postMessage({type:'synced',memory});return;}if(x.type!=='frame')throw Error('preview protocol');const f=raster.render(x.input);self.postMessage({type:'frame',id:x.id,...f},[f.pixels]);}catch{self.postMessage({type:'error',id:x.id});}};}
"""
def patch(stage,trace=True):
 if trace:q240.patch(stage)
 p=stage/'src/globe.js';s=p.read_text();original=s
 (stage/'src/preview-raster.js').write_text(raster_module(original))
 shutil.copyfile(H/'worker-controller.js',stage/'src/preview-controller.js')
 s="import {createPreviewController} from './preview-controller.js';\n"+s
 # Clone exactly the existing presentation commit tail for world-only worker.
 # Its Q240 main-thread phase marks are deliberately replaced by real worker marks + actual main commit.
 tail=extract(original,' const rasterTime=performance.now();\n lastCoarseNeeded=','}}\n ensureQualityReturn();')
 tail=one(tail,' const rasterTime=performance.now();',' const rasterTime=performance.now(),geometryTime=rasterTime-result.rasterMs,began=geometryTime-result.geometryMs;')
 if trace:
  mark=extract(tail,'\n if(window.q240Tracing){',';}',) # remove separately by regex below
  import re
  tail=re.sub(r"\n if\(window\.q240Tracing\)\{for\(const \[name,start,end\].*?performance\.measure\('q240:'\+name,\{start,end\}\);\}",'',tail,flags=re.S)
 # All UI coordinates in tail use snapshot yaw/tilt/zoom/sun. World path
 # never invokes non-world thermal/outline code, selected/probe eligibility null.
 tail=one(tail,"painted=now;dirty=false;lastQuality=quality;","painted=input.submittedAt;dirty=false;lastQuality=quality;")
 tail=one(tail,"adapt(duration,width,height,w,h,preview);","adapt(duration,width,height,w,h,preview);canvas.dataset.previewRenderer='worker';canvas.dataset.previewWorkerId=String(result.id);canvas.dataset.previewWorkerLatency=String(latency.toFixed(2));")
 controller="""
 const previewController=createPreviewController({
  url:()=>new URL(window.q217WorkerUrl?new URL('preview-raster.js',window.q217WorkerUrl):new URL('./preview-raster.js',import.meta.url)),
  base,mw,mh,onTrace:()=>!!window.q240Tracing,
  onFailure:()=>{dirty=true;request();},
  onFrame:(result,input,latency)=>{
   const now=performance.now(),rect=canvas.parentElement.getBoundingClientRect();
   // Only one completed world-motion frame can paint; hard critical guard
   // (time/layer/zoom/viewport/selection/settled) plus bounded camera age.
   if(!canDraw()||!previewAt(now)||!worldWorkerEligible()||input.solarInstant!==solarInstant||input.zoom!==zoom||input.width!==rect.width||input.height!==rect.height||input.dpr!==(devicePixelRatio||1)||latency>180||Math.hypot(wrap(yaw-input.yaw),tilt-input.tilt)*input.screenR>input.width*.25){
    if(canDraw()){dirty=true;request();}return false;
   }
   const changed=dirty||yaw!==input.yaw||tilt!==input.tilt;
   paintWorker(result,input,latency);
   dirty=changed;ensureQualityReturn();trimLater();if(spin||goal||dirty)request();
   return true;
  }
 });
 function worldWorkerEligible(){return mode==='world'&&tex===base&&zoom>1.5&&!selected&&!goal&&!probe&&!hover&&coarseCache.tiles.filter(Boolean).length+fineCache.tiles.filter(Boolean).length<=8;}
 function paintWorker(result,input,latency){
 const commitStart=performance.now(),now=commitStart,preview=true,quality='interactive',mode='world',thermal=false,heights=false;
 const {w,h,width,height,screenR,yaw,tilt,zoom,sun,solarInstant}=input,{needed,fineNeeded,finePixels,fineRequestedPixels,detailWeight,fineWeight,sz,sinTilt,iz,pxImpact,pyImpact,diameterPx,impactVisible,centerImpactIncidence,scarPixels}=result,scarMode=true;
 // Result owns a transferred RGBA array; only completed image resizes the
 // persistent Canvas, no partial blank frame while a worker job is pending.
 if(!(result.pixels instanceof ArrayBuffer)||result.pixels.byteLength!==w*h*4)throw Error('preview output bounds');
 const buffer=new ImageData(new Uint8ClampedArray(result.pixels),w,h);
 if(canvas.width!==w||canvas.height!==h){allocation.canvasResizes++;canvas.width=w;canvas.height=h;}
 """+tail+"""
 if(window.q240Tracing)performance.measure('q246:worker-commit',{start:commitStart,end:performance.now()});
 }
 function dispatchPreview(input){
 input.submittedAt=performance.now();const state=previewController.submit(input,coarseCache.tiles,fineCache.tiles);
 if(state==='submitted'){dirty=false;geom=null;buffer=null;geoKey='';shapeKey='';return true;}
 if(state==='busy')return true;return false;
 }
"""
 anchor=' function parkLater(){'
 s=one(s,anchor,controller+anchor)
 s=one(s,"parked=true;fineLoader.setMotion(false);","parked=true;previewController.terminate('park');fineLoader.setMotion(false);")
 s=one(s,"allocation:{...allocation},canvas:","allocation:{...allocation},previewWorker:previewController.stats(),canvas:")
 # Worker branch precedes current Canvas resize, leaves normal Q240 path intact.
 old=""" const began=performance.now(),{w,h}=measuredExtent(width,height,devicePixelRatio||1,zoom,preview);
 if(canvas.width!==w||canvas.height!==h){allocation.canvasResizes++;canvas.width=w;canvas.height=h;}
 const screenR=Math.min(width*.447,height*.45)*zoom,r=screenR*(w/width);
 geometry(w,h,r,tilt,preview);"""
 new=""" const began=performance.now(),{w,h}=measuredExtent(width,height,devicePixelRatio||1,zoom,preview);
 const screenR=Math.min(width*.447,height*.45)*zoom,r=screenR*(w/width);
 if(preview&&worldWorkerEligible()&&dispatchPreview({w,h,width,height,screenR,r,tilt,yaw,zoom,sun,solarInstant,impactTint,dpr:devicePixelRatio||1,trace:!!window.q240Tracing})){
  ensureQualityReturn();trimLater();if(spin||goal||dirty)request();return;
 }
 if(previewController.active)previewController.terminate('main full or incompatible');
 if(canvas.width!==w||canvas.height!==h){allocation.canvasResizes++;canvas.width=w;canvas.height=h;}
 geometry(w,h,r,tilt,preview);"""
 s=one(s,old,new)
 # Warm worker only after exact stationary high-zoom world draw; don't create on initial 100%.
 # Plain and traced tails have differing extra marks, anchor main tail before outer close.
 marker="}}\n ensureQualityReturn();trimLater();"
 req(s.count(marker)==1,'main tail anchor')
 s=s.replace(marker,"canvas.dataset.previewRenderer='main';if(!preview){if(worldWorkerEligible())previewController.warm(coarseCache.tiles,fineCache.tiles);else if(previewController.available)previewController.terminate('ineligible stationary');}}}\n ensureQualityReturn();trimLater();")
 s=one(s,"busy:pointer.size>0||!!goal||(!spin&&performance.now()<motionUntil)","busy:pointer.size>0||!!goal||(!spin&&(performance.now()<motionUntil||previewController.active))")
 p.write_text(s)
 allow=read(stage/'module-allowlist.json');allow.extend(['preview-controller.js','preview-raster.js']);(stage/'module-allowlist.json').write_bytes(pack(sorted(allow)))
def convert(src,dest,mode):
 p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
 for old in p['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink()
  if mode=='control':q240.patch(t);d['researchSourceSha256']['Q-240/instrument.py']=sha((H.parent/'Q-240/instrument.py').read_bytes())
  else:
   patch(t,mode=='worker')
   if mode=='worker':d['researchSourceSha256']['Q-240/instrument.py']=sha((H.parent/'Q-240/instrument.py').read_bytes())
   for name in ('patch.py','worker-controller.js'):d['researchSourceSha256']['Q-246/'+name]=sha((H/name).read_bytes())
  d['files']=q210.inv(t);b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
 a=[ids[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,ds,inv=q210.validate_store(dest)
 return {'ids':ids,'pointer':read(dest/'active.json'),'descriptors':ds,'bytes':sum(x.stat().st_size for x in dest.rglob('*') if x.is_file()),'files':len(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);a.add_argument('--mode',choices=['control','worker','plain'],default='worker');x=a.parse_args();print(json.dumps(convert(x.source,x.dest,x.mode),indent=2))
