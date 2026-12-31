#!/usr/bin/env python3
"""Promotion of exact final raster on isolated Q246 renderer. No live code."""
from pathlib import Path as P
import shutil,json,importlib.util,argparse
H=P(__file__).resolve().parent
def mod(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
q246=mod('q246',H.parent/'Q-246/patch.py');q210=q246.q210;sha=q210.sha;pack=q210.pack;read=q210.read;req=q210.req
def one(t,a,b):req(t.count(a)==1,'Q252 anchor '+a[:120]);return t.replace(a,b)
def candidate(stage):
 p=stage/'src/preview-raster.js';s=p.read_text()
 s=one(s,"preview=true,mode='world'","preview=!input.final,mode='world'")
 s=one(s,'Math.max(w,h)>600','(input.final?(w*h>600000||Math.max(w,h)>1600):Math.max(w,h)>600)')
 s=one(s,' const began=performance.now();',' if(input.final){geom=null;buffer=null;geoKey=shapeKey=\'\';}\n const began=performance.now();')
 s=one(s,'return {pixels:buffer.data.slice().buffer,needed,','''const renderPeak=memory(),pixels=input.final?buffer.data.buffer:buffer.data.slice().buffer;
 if(input.final){geom=null;buffer=null;geoKey=shapeKey='';}
 return {pixels,final:!!input.final,renderPeak,needed,''')
 p.write_text(s)
 p=stage/'src/preview-controller.js';s=p.read_text()
 s=one(s,'PREVIEW_TIMEOUT_MS=200;','PREVIEW_TIMEOUT_MS=200,FINAL_MAX_PIXELS=600000,FINAL_MAX_EDGE=1600,FINAL_TIMEOUT_MS=500;')
 s=one(s,'starts:0,submitted:0,painted:0,','starts:0,submitted:0,painted:0,finalSubmitted:0,finalReady:0,finalPainted:0,finalCanceled:0,finalFallback:0,finalPeakExplicitBytes:0,')
 s=one(s,'if(active){stats.discarded++;active=null;}','if(active){stats.discarded++;if(active.input.final)stats.finalCanceled++;active=null;}')
 s=one(s,"!validMemory(x.memory)||!(x.pixels instanceof ArrayBuffer)","!validMemory(x.memory)||!validMemory(x.renderPeak)||x.final!==!!active.input.final||!(x.pixels instanceof ArrayBuffer)")
 s=one(s,'const explicit=sumRemote()+x.pixels.byteLength;','''const explicit=Math.max(sumRemote()+x.pixels.byteLength,Object.values(x.renderPeak).reduce((a,b)=>a+b,0)+(x.final?0:x.pixels.byteLength));
    if(x.final)stats.finalPeakExplicitBytes=Math.max(stats.finalPeakExplicitBytes,explicit);''')
 s=one(s,"try{if(onFrame(x,j.input,latency)===true)stats.painted++;else stats.discarded++;}","""try{const accepted=onFrame(x,j.input,latency);if(x.final){if(accepted==='final-ready')stats.finalReady++;else if(accepted===true){stats.finalReady++;stats.finalPainted++;}else{stats.finalCanceled++;stats.discarded++;}}
    else if(accepted===true)stats.painted++;else stats.discarded++;}""")
 s=one(s,'geometryBytes:PREVIEW_MAX_EDGE**2*32,imageBytes:PREVIEW_MAX_EDGE**2*4','geometryBytes:FINAL_MAX_PIXELS*32,imageBytes:FINAL_MAX_PIXELS*4')
 s=one(s,"if(active||syncPending)return 'busy';const a=assets(coarse,fine);","if(active||syncPending)return 'busy';if(input.final&&(!Number.isInteger(input.w)||!Number.isInteger(input.h)||input.w<1||input.h<1||input.w*input.h>FINAL_MAX_PIXELS||Math.max(input.w,input.h)>FINAL_MAX_EDGE)){stats.finalFallback++;return false;}const a=assets(coarse,fine);")
 s=one(s,'stats.submitted++;','stats.submitted++;if(input.final)stats.finalSubmitted++;')
 s=one(s,"fail('slow preview');}},PREVIEW_TIMEOUT_MS)","fail(input.final?'slow final':'slow preview');}},input.final?FINAL_TIMEOUT_MS:PREVIEW_TIMEOUT_MS)")
 s=one(s,'return {warm,submit,terminate,get active()','''return {warm,submit,terminate,matchesTiles:(coarse,fine)=>[coarse,fine].every((v,k)=>v.every((t,i)=>t===mirrors[k][i])),recordFinalCommit:()=>stats.finalPainted++,recordFinalCancel:()=>stats.finalCanceled++,get finalActive(){return !!active?.input.final;},get active()''')
 p.write_text(s)
 p=stage/'src/globe.js';s=p.read_text()
 s=one(s,"onFailure:()=>{dirty=true;request();},","onFailure:()=>{promotion=null;readyPromotion=null;settleIntent=false;promotionFailed=true;dirty=true;request();},")
 s=one(s,"const now=performance.now(),rect=canvas.parentElement.getBoundingClientRect();\n   // Only one completed",'''const now=performance.now(),rect=canvas.parentElement.getBoundingClientRect();
   if(input.final){
    if(!promotionValid(input)||latency>500){promotion=null;readyPromotion=null;settleIntent=false;promotionFailed=true;dirty=true;request();return false;}
    readyPromotion={result,input,latency};promotionPeakHeld=Math.max(promotionPeakHeld,result.pixels.byteLength);dirty=true;request();return 'final-ready';
   }
   // Only one completed''')
 s=one(s,"dirty=changed;ensureQualityReturn();trimLater();if(spin||goal||dirty)request();","dirty=changed;ensureQualityReturn();trimLater();if(spin||goal||dirty||settleIntent)request();")
 s=one(s,"const commitStart=performance.now(),now=commitStart,preview=true,quality='interactive'","const commitStart=performance.now(),now=commitStart,preview=!input.final,quality=preview?'interactive':'settled'")
 s=one(s,"canvas.dataset.previewRenderer='worker';","canvas.dataset.previewRenderer=input.final?'worker-final':'worker';")
 s=one(s,"if(window.q240Tracing)performance.measure('q246:worker-commit',{start:commitStart,end:performance.now()});","if(window.q240Tracing)performance.measure(input.final?'q252:final-commit':'q246:worker-commit',{start:commitStart,end:performance.now()});")
 s=one(s,' function parkLater(){',''' let promotion=null,readyPromotion=null,settleIntent=false,promotionFailed=false,promotionCapRejects=0,promotionCanceled=0,promotionPeakHeld=0;
 function finalEligible(){return mode==='world'&&tex===base&&zoom>1.5&&!selected&&!goal&&!probe&&!spin&&!pointer.size&&coarseCache.tiles.filter(Boolean).length+fineCache.tiles.filter(Boolean).length<=8;}
 function promotionValid(input){
  const rect=canvas.parentElement.getBoundingClientRect();
  return canDraw()&&finalEligible()&&input.solarInstant===solarInstant&&input.yaw===yaw&&input.tilt===tilt&&input.zoom===zoom&&input.width===rect.width&&input.height===rect.height&&input.dpr===(devicePixelRatio||1)&&input.hold===motionUntil&&input.workerUrl===window.q217WorkerUrl&&previewController.matchesTiles(coarseCache.tiles,fineCache.tiles);
 }
 function cancelPromotion(reason){
  if(readyPromotion)previewController.recordFinalCancel();
  if(promotion||readyPromotion){promotionCanceled++;promotion=null;readyPromotion=null;if(previewController.finalActive)previewController.terminate(reason);}
 }
 function handlePromotion(now,preview){
  if(promotion){
   if(!promotionValid(promotion)){cancelPromotion('final state changed');dirty=true;settleIntent=false;}
   else if(readyPromotion){
    promotionPeakHeld=Math.max(promotionPeakHeld,readyPromotion.result.pixels.byteLength);
    if(now<motionUntil){ensureQualityReturn();return true;}
    const {result,input,latency}=readyPromotion;promotion=null;readyPromotion=null;settleIntent=false;
    paintWorker(result,input,latency);previewController.recordFinalCommit();trimLater();
    return true;
   }else{ensureQualityReturn();return true;}
  }
  if(lastQuality!=='interactive'||promotionFailed||!finalEligible()||(!settleIntent&&preview))return false;
  if(previewController.active){if(settleIntent)return true;return false;}
  const rect=canvas.parentElement.getBoundingClientRect(),width=rect.width,height=rect.height,dpr=devicePixelRatio||1;
  const {w,h}=measuredExtent(width,height,dpr,zoom,false),screenR=Math.min(width*.447,height*.45)*zoom,r=screenR*(w/width);
  // Do not change the original settled extent to fit the budget.
  if(!width||!height||w*h>600000||Math.max(w,h)>1600){promotionCapRejects++;promotionFailed=true;settleIntent=false;return false;}
  const input={final:true,w,h,width,height,dpr,screenR,r,tilt,yaw,zoom,sun,solarInstant,impactTint,hold:motionUntil,workerUrl:window.q217WorkerUrl,trace:!!window.q240Tracing,submittedAt:now};
  const state=previewController.submit(input,coarseCache.tiles,fineCache.tiles);
  if(state==='submitted'){promotion=input;dirty=false;geom=null;buffer=null;geoKey=shapeKey='';ensureQualityReturn();return true;}
  if(state==='busy'){dirty=true;request();return true;}
  promotionFailed=true;settleIntent=false;return false;
 }
 function parkLater(){''')
 s=one(s,"parked=true;previewController.terminate('park');","parked=true;cancelPromotion('park');settleIntent=false;previewController.terminate('park');")
 s=one(s,"previewWorker:previewController.stats(),","previewWorker:{...previewController.stats(),promotionActive:!!promotion,readyPromotion:!!readyPromotion,promotionHeldBytes:readyPromotion?.result.pixels.byteLength||0,promotionPeakHeld,promotionCapRejects,promotionCanceled},")
 s=one(s,"if(quality!==lastQuality)dirty=true;","if(quality!==lastQuality)dirty=true;\n if(handlePromotion(now,preview))return;")
 # Reset after each new gesture or wheel hold, not on promotion timeout.
 s=one(s,"function holdMotion(now=performance.now(),duration=MOTION_SETTLE_MS){","function holdMotion(now=performance.now(),duration=MOTION_SETTLE_MS){\n  cancelPromotion('new motion');settleIntent=false;promotionFailed=false;")
 s=one(s,"clearProbe();\n pointer.set(e.pointerId,","cancelPromotion('new pointer');settleIntent=false;promotionFailed=false;clearProbe();\n pointer.set(e.pointerId,")
 s=one(s,"if(!pointer.size&&(p.moved||p.multi||lastQuality==='interactive'))holdMotion();","if(!pointer.size&&(p.moved||p.multi||lastQuality==='interactive')){holdMotion();settleIntent=true;}")
 s=one(s,"performance.now()<motionUntil||previewController.active","performance.now()<motionUntil||previewController.active||!!promotion")
 # No fake continuous draw during hold. Actual callback wakes when complete or
 # original settle timer fires. A canceled result leaves original main fallback.
 p.write_text(s)
def convert(src,dest,mode):
 p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
 for old in p['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink()
  q246.patch(t,mode!='plain')
  if mode!='plain':d['researchSourceSha256']['Q-240/instrument.py']=sha((H.parent/'Q-240/instrument.py').read_bytes())
  for n in ('patch.py','worker-controller.js'):d['researchSourceSha256']['Q-246/'+n]=sha((H.parent/'Q-246'/n).read_bytes())
  if mode!='control':candidate(t);d['researchSourceSha256']['Q-252/patch.py']=sha((H/'patch.py').read_bytes())
  d['files']=q210.inv(t);b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
 a=[ids[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,ds,inv=q210.validate_store(dest)
 return {'ids':ids,'pointer':read(dest/'active.json'),'descriptors':ds,'bytes':sum(x.stat().st_size for x in dest.rglob('*') if x.is_file()),'files':len(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);a.add_argument('--mode',choices=['control','candidate','plain'],default='candidate');x=a.parse_args();print(json.dumps(convert(x.source,x.dest,x.mode),indent=2))
