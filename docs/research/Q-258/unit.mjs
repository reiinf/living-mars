import fs from 'node:fs';import path from 'node:path';import assert from'node:assert/strict';import {pathToFileURL}from'node:url';
const [baseDir,candDir]=process.argv.slice(2),imp=(dir,n)=>import(pathToFileURL(path.join(dir,n))),orig=await imp(baseDir,'globe.js'),{createPreviewRaster}=await imp(candDir,'preview-raster.js'),{createPreviewController}=await imp(candDir,'preview-controller.js');
const {clamp}=await imp(baseDir,'static-constants.js'),solar=await imp(baseDir,'solar.js'),thermal=await imp(baseDir,'thermal-map.js'),impact=await imp(baseDir,'impact.js'),lod=await imp(baseDir,'detail-lod.js');
const T=Math.PI*2,R=Math.PI/180;let checks=0;const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++};
const text=fs.readFileSync(path.join(baseDir,'globe.js'),'utf8'),slice=(a,b)=>{const i=text.indexOf(a),j=text.indexOf(b,i);assert.ok(i>=0&&j>i);return text.slice(i,j)};
const geom=slice(" let shapeKey='';const allocation=",' function canDraw()'),body=slice(' geometry(w,h,r,tilt,preview);const geometryTime=performance.now();',' const rasterTime=performance.now();');
function reference(source,coarse,fine,mw,mh){
 const deps={clamp,T,R,...solar,...thermal,...impact,...lod,...orig};
 const names=['clamp','T','R','surfaceLatitudePart','surfaceTemperature','THERMAL_LUT','thermalIndex','isothermInk','IMPACT_RIM_SIN','IMPACT_SUPPORT_ANGLE','impactFrame','impactPatch','sampleImpact','impactIncidence','FINE_LEVEL','fineBlend','blendRelief','pairFine','pairCoarse','project'];
 return new Function('deps','base','coarseCache','fineCache','mw','mh',`const {${names.join(',')}}=deps;
 let geom=null,buffer=null,geoKey='';const ctx={createImageData(w,h){return {width:w,height:h,data:new Uint8ClampedArray(w*h*4)}}};
 const scarScratch=new Float64Array(5),scarSupport=Math.sin(IMPACT_SUPPORT_ANGLE)*1.01;
 ${geom}
 return input=>{const {w,h,width,height,screenR,r,tilt,yaw,zoom,sun,impactTint}=input,preview=!input.final,mode='world',meanTemp=null,thermalAmplitude=0,heightTex=null,tex=base,began=performance.now();${body}
 return {pixels:buffer.data.slice().buffer,needed,fineNeeded,finePixels,fineRequestedPixels,detailWeight,fineWeight,sz,sinTilt,iz,pxImpact,pyImpact,diameterPx,impactVisible,centerImpactIncidence,scarPixels};};`)(deps,source,{tiles:coarse},{tiles:fine},mw,mh);
}
const mw=1440,mh=720,base=new Uint8ClampedArray(mw*mh*4);for(let i=0;i<base.length;i++)base[i]=(i*37+(i>>>8))&255;
const coarse=Array(8).fill(null),fine=Array(32).fill(null);
for(const [a,ids]of [[coarse,[0,1,4,5]],[fine,[0,3,11,16]]])for(const id of ids){const v=new Uint8Array(1536**2);for(let j=0;j<v.length;j++)v[j]=(j*31+(j>>>8)+id*17)&255;a[id]=v;}
const candidate=createPreviewRaster(),changes=[];for(const [level,a]of [[0,coarse],[1,fine]])for(let i=0;i<a.length;i++)if(a[i])changes.push({level,id:i,data:a[i]});
candidate.sync({base,mw,mh,changes});const ref=reference(base,coarse,fine,mw,mh);let pixels=0,frames=0;
for(const [w,h,width,height,zoom,final]of [[280,247,356,314,7.986077845,false],[400,353,356,314,7.986077845,false],[712,628,356,314,7.986077845,true],[592,566,296,283,7.986077845,true],[703,488,703,488,7.986077845,true],[1000,600,1000,600,1.84,true],[280,268,296,282,7.986077845,false],[600,416,703,488,3.8,false]]){
 for(const [yaw,tilt]of [[.25,.2],[.11,.2],[0,-.8],[Math.PI-.0001,1.4],[-Math.PI+.0001,-1.2],[165.4*R,8.3*R],[1.3,-.4]]){
  const screenR=Math.min(width*.447,height*.45)*zoom,r=screenR*(w/width),input={w,h,width,height,screenR,r,tilt,yaw,zoom,sun:{lat:8.1,lon:-70.5},impactTint:[123,82,61],trace:false,final,prefetch:final};
  const a=ref(input);let plan=null;const b=candidate.render(input,p=>{plan=p;return false;});if(final){eq(plan.needed,a.needed);eq(plan.fineNeeded,a.fineNeeded);eq(plan.finePixels,a.finePixels);eq(plan.fineRequestedPixels,a.fineRequestedPixels);eq(plan.count,w*h>=plan.count?plan.count:-1);}
  eq(Buffer.from(a.pixels),Buffer.from(b.pixels),'exact entire worker raster');eq(b.final,final);if(final){eq(b.memory.geometryBytes,0);eq(b.memory.imageBytes,0);eq(b.renderPeak.geometryBytes,w*h*32);eq(b.renderPeak.imageBytes,w*h*4);}for(const k of Object.keys(a))if(k!=='pixels')eq(a[k],b[k],k);pixels+=w*h;frames++;
 }
}
// A real sparse mirror: exact full geometry paused, then tile arrivals
// replace only demanded immutable references and resume same geometry.
let resumes=0,maskPixels=0;
for(const [yaw,tilt]of [[.10,.20],[Math.PI-.0001,1.4],[-Math.PI+.0001,-1.2],[165.4*R,8.3*R]]){
 const c=Array(8).fill(null),f=Array(32).fill(null),raster=createPreviewRaster();raster.sync({base,mw,mh});
 const w=703,h=488,width=703,height=488,zoom=7.986077845,screenR=Math.min(width*.447,height*.45)*zoom,input={final:true,prefetch:true,w,h,width,height,screenR,r:screenR*(w/width),yaw,tilt,zoom,sun:{lat:8.1,lon:-70.5},impactTint:[123,82,61],trace:false};
 const refSparse=reference(base,c,f,mw,mh),old=refSparse(input),plan=raster.render(input,()=>true);eq(plan.paused,true);eq(plan.needed,old.needed);eq(plan.fineNeeded,old.fineNeeded);eq(plan.finePixels,old.finePixels);eq(plan.fineRequestedPixels,old.fineRequestedPixels);eq(plan.memory.geometryBytes,w*h*32);eq(plan.memory.imageBytes,w*h*4);
 const changes=[];for(const [level,a,mask]of [[0,c,plan.needed],[1,f,plan.fineNeeded]])for(let id=0;id<a.length&&changes.length<2;id++)if(mask[id]){const data=new Uint8Array(1536**2);for(let j=0;j<data.length;j++)data[j]=(j*13+id*19)&255;a[id]=data;changes.push({level,id,data});}
 raster.sync({changes});const b=raster.render(input,null,true),refNew=refSparse(input);eq(Buffer.from(b.pixels),Buffer.from(refNew.pixels),'resume exact new immutable decoded data');
 let called=false;const gatedOff=raster.render({...input,prefetch:false},()=>{called=true;return true;});eq(called,false);eq(Buffer.from(gatedOff.pixels),Buffer.from(refNew.pixels),'gate-off exact unchanged final raster');for(const k of Object.keys(refNew))if(k!=='pixels')eq(b[k],refNew[k],k);eq(b.memory.geometryBytes,0);eq(b.memory.imageBytes,0);resumes++;maskPixels+=w*h;
}
const memory=candidate.memory();assert.ok(memory.tileBytes===8*1536**2&&memory.geometryBytes<=600**2*32);checks++;
const cap=createPreviewRaster();assert.throws(()=>cap.sync({base,mw,mh,changes:[...changes,{level:1,id:20,data:fine[0]}]}),/cap/);checks++;
assert.throws(()=>candidate.render({w:601,h:100,width:356,height:314,screenR:100,r:100,tilt:0,yaw:0,zoom:8,sun:{lat:0,lon:0},impactTint:[0,0,0]}),/bounds/);checks++;
// Actual controller protocol under deterministic mock Worker. No extra active
// jobs, stale generation ignored, hard mirror cap & timeout fallback.
let instance;class MockWorker{constructor(){instance=this;this.messages=[];}postMessage(x){this.messages.push(x);}terminate(){this.dead=true;}emit(x){this.onmessage({data:x});}}
const oldWorker=globalThis.Worker;globalThis.Worker=MockWorker;let painted=0,failures=0;
try{
 const c=createPreviewController({url:()=>new URL('http://localhost/preview-raster.js'),base,mw,mh,onFrame:()=>{painted++;return false;},onFailure:()=>failures++});
 c.warm(coarse,fine);const first=instance;eq(first.messages.length,1);eq(c.submit({},coarse,fine),'busy');const m={sourceBytes:base.length,tileBytes:8*1536**2,geometryBytes:0,imageBytes:0,scarBytes:0};first.emit({type:'synced',memory:m});eq(c.matchesTiles(coarse,fine),true);const changed=fine.slice();changed[0]=new Uint8Array(1536**2);eq(c.matchesTiles(coarse,changed),false);eq(c.submit({},coarse,fine),'submitted');eq(c.submit({},coarse,fine),'busy');const job=first.messages.at(-1);first.emit({type:'frame',id:job.id,memory:m,renderPeak:m,final:false,pixels:new ArrayBuffer(4),needed:new Uint8Array(8),fineNeeded:new Uint32Array(32),geometryMs:1,rasterMs:1});eq(painted,1);eq(c.stats().discarded,1);
 eq(c.submit({},coarse,fine),'submitted');c.terminate('park');first.emit({type:'frame',id:job.id,memory:m,renderPeak:m,final:false,pixels:new ArrayBuffer(4),needed:new Uint8Array(8),fineNeeded:new Uint32Array(32),geometryMs:1,rasterMs:1});eq(painted,1);
 const tooMany=fine.slice();tooMany[20]=fine[0];eq(c.submit({},coarse,tooMany),false);eq(c.stats().fallback,1);eq(c.submit({final:true,w:1001,h:600},coarse,fine),false);eq(c.stats().finalFallback,1);eq(c.submit({},coarse,fine),'submitted');await new Promise(r=>setTimeout(r,240));eq(failures,1);eq(c.stats().timeouts,1);eq(c.stats().worker,false);c.terminate();
}finally{globalThis.Worker=oldWorker;}
let masks=0,commits=0;globalThis.Worker=MockWorker;
try{
 const c0=Array(8).fill(null),f0=Array(32).fill(null),newFine=new Uint8Array(1536**2);c0[0]=new Uint8Array(1536**2);
 const qc=createPreviewController({url:()=>new URL('http://localhost/preview-raster.js'),base,mw,mh,onDemand:()=>{masks++;return true;},onFrame:()=>{commits++;return 'final-ready';}});
 eq(qc.submit({final:true,prefetch:true,w:100,h:100},c0,f0),'submitted');const first=instance,job=first.messages.at(-1),m={sourceBytes:base.length,tileBytes:1536**2,geometryBytes:10000*32,imageBytes:10000*4,scarBytes:0},need=new Uint32Array(32);need[2]=100;
 first.emit({type:'demand',id:job.id,memory:m,needed:new Uint8Array(8),fineNeeded:need,loaded:1,missing:1,count:10000});eq(masks,1);eq(qc.awaitingDemand,true);eq(qc.submit({},c0,f0),'busy');f0[2]=newFine;eq(qc.resumeFinal(c0,f0),true);eq(qc.awaitingDemand,false);eq(first.messages.at(-1).type,'resume');eq(first.messages.at(-1).id,job.id);eq(qc.stats().finalSubmitted,1);eq(qc.stats().gatedFinals,1);eq(qc.resumeFinal(c0,f0),false);
 const finalMem={...m,tileBytes:2*1536**2,geometryBytes:0,imageBytes:0};first.emit({type:'frame',id:job.id,final:true,memory:finalMem,renderPeak:{...m,tileBytes:2*1536**2},pixels:new ArrayBuffer(40000),needed:new Uint8Array(8),fineNeeded:need,geometryMs:0,rasterMs:1});eq(commits,1);qc.recordFinalCommit();eq(qc.stats().finalPainted,1);
 eq(qc.submit({final:true,prefetch:true,w:100,h:100},c0,f0),'submitted');const newJob=first.messages.at(-1);qc.terminate('new camera');first.emit({type:'demand',id:newJob.id,memory:finalMem,needed:new Uint8Array(8),fineNeeded:need,loaded:2,missing:1,count:10000});eq(masks,1);eq(qc.stats().worker,false);
 let rejected=0,unexpected=0;
 for(const [prefetch,missing]of [[true,3],[false,1]]){
  const bad=createPreviewController({url:()=>new URL('http://localhost/preview-raster.js'),base,mw,mh,onDemand:()=>{unexpected++;return true;},onFrame:()=>false,onFailure:()=>rejected++});
  eq(bad.submit({final:true,prefetch,w:100,h:100},c0,f0),'submitted');const w=instance,j=w.messages.at(-1);w.emit({type:'demand',id:j.id,memory:finalMem,needed:new Uint8Array(8),fineNeeded:need,loaded:2,missing,count:10000});eq(bad.stats().worker,false);eq(bad.stats().finalCanceled,1);eq(bad.stats().demandAccepted,0);
 }
 eq(rejected,2);eq(unexpected,0);
 const dup=createPreviewController({url:()=>new URL('http://localhost/preview-raster.js'),base,mw,mh,onDemand:()=>true,onFrame:()=>false,onFailure:()=>rejected++});
 eq(dup.submit({final:true,prefetch:true,w:100,h:100},c0,f0),'submitted');const dw=instance,dj=dw.messages.at(-1),dm={type:'demand',id:dj.id,memory:finalMem,needed:new Uint8Array(8),fineNeeded:need,loaded:2,missing:1,count:10000};
 dw.emit(dm);eq(dup.stats().demandAccepted,1);eq(dup.resumeFinal(c0,f0),true);dw.emit(dm);eq(dup.stats().worker,false);eq(dup.stats().demandAccepted,1);eq(rejected,3);
}finally{globalThis.Worker=oldWorker;}
console.log(JSON.stringify({status:'PASS',checks,frames,pixels,resumes,maskPixels,memory},null,2));
