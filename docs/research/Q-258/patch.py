#!/usr/bin/env python3
"""Exact bounded final-demand pause/resume on Q252 safety presentation artifact."""
from pathlib import Path as P
import shutil,json,importlib.util,argparse
H=P(__file__).resolve().parent
def mod(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
q252=mod('q252',H.parent/'Q-252/patch.py');q210=q252.q210;sha=q210.sha;pack=q210.pack;read=q210.read;req=q210.req
def one(t,a,b):req(t.count(a)==1,'Q258 anchor '+a[:120]);return t.replace(a,b)
PLAN="""// Exact demand from the SAME full geometry arrays and Float32 projection.
 // Interior only marks the tile; seam/pole fallback calls the unchanged
 // Q240 samplers, preserving distinct-count and polar clamp semantics.
 function planDemand(us,vs,count,offset,detailWeight,fineWeight){
  const needed=new Uint8Array(8),fineNeeded=new Uint32Array(32);let finePixels=0,fineRequestedPixels=0;
  if(detailWeight>0)for(let i=0;i<count;i++){
   let u=us[i]+offset;if(u>=mw)u-=mw;if(u>=mw)u-=mw;
   const lu=u/mw,lv=vs[i],xx=((lu+1)-1)*12288,yy=clamp(lv*6144,0,6143);
   let wantCoarse=true,cx,cy;
   if(fineWeight>0){
    fineRequestedPixels++;
    const x=xx|0,y=yy|0,col=(x/1536)|0,row=(y/1536)|0,tx=x-col*1536,ty=y-row*1536,id=row*8+col;
    let present;if(tx===1535||ty===1535||x>=12288||y>=6143)present=sampleDetailLevel(fine,fineNeeded,lu,lv)!==null;
    else{fineNeeded[id]++;present=!!fine[id];}
    if(present){finePixels++;wantCoarse=fineWeight<1;}
    cx=xx*.5;cy=Math.min(3071,yy*.5);
   }else{cx=((lu+1)-1)*6144;cy=clamp(lv*3072,0,3071);}
   if(wantCoarse){const x=cx|0,y=cy|0,col=(x/1536)|0,row=(y/1536)|0,tx=x-col*1536,ty=y-row*1536;
    if(tx===1535||ty===1535||x>=6144||y>=3071)sampleRelief(coarse,needed,lu,lv);else needed[row*4+col]=1;}
  }
  const missing=needed.reduce((n,x,i)=>n+(x>0&&!coarse[i]?1:0),0)+fineNeeded.reduce((n,x,i)=>n+(x>0&&!fine[i]?1:0),0);
  const loaded=coarse.filter(Boolean).length+fine.filter(Boolean).length;
  return {needed,fineNeeded,finePixels,fineRequestedPixels,count,missing,loaded};
 }
"""
def patch(stage):
 p=stage/'src/preview-raster.js';s=p.read_text()
 s=one(s,' function render(input){',PLAN+' function render(input,onDemand=null,resume=false){')
 s=one(s,"if(input.final){geom=null;buffer=null;geoKey=shapeKey='';}\n const began","if(input.final&&!resume){geom=null;buffer=null;geoKey=shapeKey='';}\n const began")
 s=one(s,' let finePixels=0,fineRequestedPixels=0;\n const [sx,sy,sz]',""" if(input.final&&!resume&&onDemand){
  const start=performance.now(),plan=planDemand(us,vs,count,offset,detailWeight,fineWeight);
  if(trace)performance.measure('q258:demand-scan',{start,end:performance.now()});
  if(onDemand(plan)){if(trace)performance.measure('q258:demand-geometry',{start:began,end:geometryTime});return {paused:true,...plan,memory:memory()};}
 }
 let finePixels=0,fineRequestedPixels=0;
 const [sx,sy,sz]""")
 # Don't mislabel the extra demand scan as normal raster time.
 s=one(s,' let finePixels=0,fineRequestedPixels=0;\n const [sx,sy,sz]',' const rasterStart=input.final?performance.now():geometryTime;\n let finePixels=0,fineRequestedPixels=0;\n const [sx,sy,sz]')
 s=one(s,"'q246:worker-raster',{start:geometryTime,end:rasterTime}","'q246:worker-raster',{start:rasterStart,end:rasterTime}")
 s=one(s,'rasterMs:rasterTime-geometryTime','rasterMs:rasterTime-rasterStart')
 i=s.index("if(typeof WorkerGlobalScope!=='undefined'")
 s=s[:i]+"""if(typeof WorkerGlobalScope!=='undefined'&&self instanceof WorkerGlobalScope){
 const raster=createPreviewRaster();let pending=null;
 self.onmessage=e=>{const x=e.data||{};try{
  if(pending&&x.type!=='resume')throw Error('demand job already paused');
  const memory=raster.sync(x);if(x.type==='sync'){self.postMessage({type:'synced',memory});return;}
  if(x.type==='resume'){if(!pending||x.id!==pending.id)throw Error('stale demand resume');const j=pending;pending=null;const f=raster.render(j.input,null,true);self.postMessage({type:'frame',id:j.id,...f},[f.pixels]);return;}
  if(x.type!=='frame')throw Error('preview protocol');
  const f=raster.render(x.input,plan=>plan.missing>0&&plan.missing<=2&&plan.loaded+plan.missing<=8);
  if(f.paused){pending={id:x.id,input:x.input};self.postMessage({type:'demand',id:x.id,...f});return;}
  self.postMessage({type:'frame',id:x.id,...f},[f.pixels]);
 }catch{pending=null;self.postMessage({type:'error',id:x.id});}};
}
"""
 p.write_text(s)
 p=stage/'src/preview-controller.js';s=p.read_text()
 s=one(s,'onFrame,onFailure,onBounds,onTrace=','onFrame,onDemand,onFailure,onBounds,onTrace=')
 s=one(s,'finalPeakExplicitBytes:0,','finalPeakExplicitBytes:0,demandReceived:0,demandAccepted:0,demandRejected:0,demandResumed:0,demandMissing:0,demandWaitMs:0,demandPeakBytes:0,')
 s=one(s,"if(x.type!=='frame'||!active","""if(x.type==='demand'){
     if(!active?.input.final||active.awaiting||active.resumed||x.id!==active.id||!validMemory(x.memory)||!(x.needed instanceof Uint8Array)||x.needed.length!==8||x.needed.some(v=>v>1)||!(x.fineNeeded instanceof Uint32Array)||x.fineNeeded.length!==32||x.fineNeeded.some(v=>v>active.input.w*active.input.h)||!Number.isInteger(x.count)||x.count<0||x.count>active.input.w*active.input.h||!Number.isInteger(x.missing)||x.missing<1||x.missing>2||x.loaded!==mirrorBytes/PREVIEW_TILE_BYTES||x.loaded+x.missing>PREVIEW_TILE_CAP){fail('invalid final demand');return;}
     pendingCopyBytes=0;remote=x.memory;active.awaiting=true;active.demandAt=performance.now();stats.demandReceived++;stats.demandPeakBytes=Math.max(stats.demandPeakBytes,sumRemote());stats.peakExplicitBytes=Math.max(stats.peakExplicitBytes,sumRemote());
     try{if(onDemand?.(x,active.input)!==true){stats.demandRejected++;fail('stale final demand');return;}stats.demandAccepted++;stats.demandMissing+=x.missing;}
     catch{fail('demand callback');return;}onBounds?.('demand');return;
    }
    if(x.type!=='frame'||!active||active.awaiting""")
 s=one(s,'return {warm,submit,terminate,matchesTiles:','''function resumeFinal(coarse,fine){
  if(!active?.awaiting||active.resumed||!worker)return false;const a=assets(coarse,fine);
  if(!a){fail('final demand mirror cap');return false;}
  try{const j=active;j.awaiting=false;j.resumed=true;stats.demandResumed++;stats.demandWaitMs+=performance.now()-j.demandAt;post({type:'resume',id:j.id},a);return true;}
  catch{fail('final demand resume');return false;}
 }
 return {warm,submit,resumeFinal,terminate,matchesTiles:''')
 s=one(s,'get finalActive(){return !!active?.input.final;}','get finalActive(){return !!active?.input.final;},get awaitingDemand(){return !!active?.awaiting;}')
 s=one(s,'active:!!active,syncPending,worker:','active:!!active,awaitingDemand:!!active?.awaiting,syncPending,worker:')
 p.write_text(s)
 p=stage/'src/globe.js';s=p.read_text()
 s=one(s,'onFailure:()=>{promotion=null;','onFailure:()=>{clearDemand(true);promotion=null;')
 s=one(s,'onFrame:(result,input,latency)=>{','onDemand:(plan,input)=>acceptDemand(plan,input),\n  onFrame:(result,input,latency)=>{')
 s=one(s,"let promotion=null,readyPromotion=null,settleIntent=false,promotionFailed=false,promotionCapRejects=0,promotionCanceled=0,promotionPeakHeld=0;","""let promotion=null,readyPromotion=null,settleIntent=false,promotionFailed=false,promotionCapRejects=0,promotionCanceled=0,promotionPeakHeld=0;
 let demandLease=null,demandTimer=0;const demandStats={accepted:0,loadsPlanned:0,allReady:0,deadline:0,canceled:0,rejected:0,resume:0};
 function missingDemand(plan){
  return plan.needed.reduce((n,x,i)=>n+(x>0&&!coarseCache.tiles[i]?1:0),0)+plan.fineNeeded.reduce((n,x,i)=>n+(x>0&&!fineCache.tiles[i]?1:0),0);
 }
 function clearDemand(restore){
  if(demandTimer)clearTimeout(demandTimer);demandTimer=0;
  if(demandLease){demandLease=null;if(restore){demandStats.canceled++;coarseCache.update(lastCoarseNeeded);fineCache.update(lastFineNeeded);}}
 }
 function acceptDemand(plan,input){
  const start=performance.now(),loaded=coarseCache.tiles.filter(Boolean).length+fineCache.tiles.filter(Boolean).length;
  if(demandLease||!promotionValid(input)||promotion!==input||missingDemand(plan)!==plan.missing||loaded!==plan.loaded||loaded+plan.missing>8){demandStats.rejected++;return false;}
  // Exact full-frame mask, not a geographical bounding box, and no UI claim.
  // At most two newly needed immutable tiles, once per final job.
  demandLease={plan,input,waiting:true,deadline:Math.min(start+160,input.submittedAt+330)};
  demandStats.accepted++;demandStats.loadsPlanned+=plan.missing;fineLoader.setMotion(false);
  coarseCache.update(plan.needed);fineCache.update(plan.fineNeeded);
  demandTimer=setTimeout(()=>{demandTimer=0;dirty=true;request();},Math.max(0,demandLease.deadline-performance.now()));
  if(window.q240Tracing)performance.measure('q258:demand-apply',{start,end:performance.now()});
  dirty=true;request();return true;
 }""")
 s=one(s,"&&previewController.matchesTiles(coarseCache.tiles,fineCache.tiles);","&&(demandLease?.waiting||previewController.matchesTiles(coarseCache.tiles,fineCache.tiles));")
 s=one(s,"function cancelPromotion(reason){\n  if(readyPromotion)","function cancelPromotion(reason){\n  clearDemand(true);if(readyPromotion)")
 s=one(s,"else if(readyPromotion){\n    promotionPeakHeld","""else if(demandLease?.waiting){
    const missing=missingDemand(demandLease.plan),cs=coarseCache.summary(demandLease.plan.needed),fs=fineCache.summary(demandLease.plan.fineNeeded);
    if(missing&&now<demandLease.deadline&&(cs.loading||fs.loading||cs.inflight||fs.inflight))return true;
    if(!missing)demandStats.allReady++;else demandStats.deadline++;
    if(demandTimer)clearTimeout(demandTimer);demandTimer=0;demandLease.waiting=false;demandStats.resume++;
    if(!previewController.resumeFinal(coarseCache.tiles,fineCache.tiles)){clearDemand(true);promotion=null;readyPromotion=null;promotionFailed=true;settleIntent=false;dirty=true;return false;}
    return true;
   }
   else if(readyPromotion){
    promotionPeakHeld""")
 s=one(s,"const {result,input,latency}=readyPromotion;promotion=null;readyPromotion=null;settleIntent=false;","const {result,input,latency}=readyPromotion;clearDemand(false);promotion=null;readyPromotion=null;settleIntent=false;")
 # Explicitly restore demand before failure from a late tile change; onFrame returns false and no original intent remains.
 s=one(s,"if(!promotionValid(input)||latency>500){promotion=null;","if(!promotionValid(input)||latency>500){clearDemand(true);promotion=null;")
 s=one(s,"promotionCapRejects,promotionCanceled},canvas:","promotionCapRejects,promotionCanceled,demandLease:!!demandLease,demandWaiting:!!demandLease?.waiting,demandStats:{...demandStats}},canvas:")
 p.write_text(s)
def convert(src,dest):
 p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
 for old in p['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink();patch(t)
  d['researchSourceSha256']['Q-258/patch.py']=sha((H/'patch.py').read_bytes());d['files']=q210.inv(t);b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
 a=[ids[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,ds,inv=q210.validate_store(dest)
 return {'ids':ids,'pointer':read(dest/'active.json'),'descriptors':ds,'files':len(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);x=a.parse_args();print(json.dumps(convert(x.source,x.dest),indent=2))
