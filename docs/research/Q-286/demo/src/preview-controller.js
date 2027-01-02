// Presentation-only world preview. One active job, bounded cloned assets,
// single existing Canvas commits on main thread; never a world solver.
export const PREVIEW_TILE_CAP=8,PREVIEW_TILE_BYTES=1536*1536,PREVIEW_MAX_EDGE=600,PREVIEW_TIMEOUT_MS=200,FINAL_MAX_PIXELS=600000,FINAL_MAX_EDGE=1600,FINAL_TIMEOUT_MS=500;
export function createPreviewController({url,base,mw,mh,onFrame,onFailure,onBounds,onTrace=()=>false}){
 let worker=null,active=null,syncPending=false,pendingCopyBytes=0,id=0,generation=0,baseSent=false,mirrors=[Array(8).fill(null),Array(32).fill(null)],idleTimer=0,jobTimer=0,disabledUntil=0;
 const stats={starts:0,submitted:0,painted:0,finalSubmitted:0,finalReady:0,finalPainted:0,finalCanceled:0,finalFallback:0,finalPeakExplicitBytes:0,discarded:0,fallback:0,timeouts:0,terminated:0,syncs:0,copyBytes:0,peakMirrorBytes:0,peakExplicitBytes:0,lastLatencyMs:0,maxLatencyMs:0,lastWorkerMs:0};
 let remote={sourceBytes:0,tileBytes:0,geometryBytes:0,imageBytes:0,scarBytes:0},mirrorBytes=0;
 const clear=()=>{if(idleTimer)clearTimeout(idleTimer);if(jobTimer)clearTimeout(jobTimer);idleTimer=jobTimer=0};
 function terminate(reason='release'){
  clear();generation++;if(worker){try{worker.terminate()}catch{}worker=null;stats.terminated++;}if(active){stats.discarded++;if(active.input.final)stats.finalCanceled++;active=null;}syncPending=false;pendingCopyBytes=0;baseSent=false;mirrors=[Array(8).fill(null),Array(32).fill(null)];mirrorBytes=0;remote={sourceBytes:0,tileBytes:0,geometryBytes:0,imageBytes:0,scarBytes:0};onBounds?.(reason);
 }
 function fail(reason){terminate(reason);disabledUntil=performance.now()+1000;onFailure?.(reason);}
 function touch(){if(idleTimer)clearTimeout(idleTimer);idleTimer=setTimeout(()=>{if(active||syncPending){touch();return;}terminate('quiet');},3000)}
 function ensure(){
  if(worker)return true;if(typeof Worker!=='function'||performance.now()<disabledUntil)return false;
  try{const epoch=++generation,w=new Worker(url(),{type:'module'});worker=w;stats.starts++;
   w.onmessage=e=>{if(worker!==w||generation!==epoch)return;const x=e.data||{};if(x.type==='error'){fail('worker error');return;}
    if(x.type==='synced'){if(!syncPending||!validMemory(x.memory)){fail('invalid sync memory');return;}syncPending=false;pendingCopyBytes=0;if(jobTimer)clearTimeout(jobTimer);jobTimer=0;remote=x.memory;stats.peakExplicitBytes=Math.max(stats.peakExplicitBytes,sumRemote());onBounds?.('sync');return;}
    if(x.type!=='frame'||!active||x.id!==active.id||!validMemory(x.memory)||!validMemory(x.renderPeak)||x.final!==!!active.input.final||!(x.pixels instanceof ArrayBuffer)||(active.input.final&&x.pixels.byteLength!==active.input.w*active.input.h*4)||!(x.needed instanceof Uint8Array)||x.needed.length!==8||!(x.fineNeeded instanceof Uint32Array)||x.fineNeeded.length!==32||![x.geometryMs,x.rasterMs].every(v=>Number.isFinite(v)&&v>=0)){fail('worker protocol');return;}
    const j=active;active=null;pendingCopyBytes=0;if(jobTimer)clearTimeout(jobTimer);jobTimer=0;remote=x.memory;
    const latency=performance.now()-j.started;stats.lastLatencyMs=latency;stats.maxLatencyMs=Math.max(stats.maxLatencyMs,latency);stats.lastWorkerMs=x.geometryMs+x.rasterMs;
    const explicit=Math.max(sumRemote()+x.pixels.byteLength,Object.values(x.renderPeak).reduce((a,b)=>a+b,0)+(x.final?0:x.pixels.byteLength));
    if(x.final)stats.finalPeakExplicitBytes=Math.max(stats.finalPeakExplicitBytes,explicit);stats.peakExplicitBytes=Math.max(stats.peakExplicitBytes,explicit);
    try{const accepted=onFrame(x,j.input,latency);if(x.final){if(accepted==='final-ready')stats.finalReady++;else if(accepted===true){stats.finalReady++;stats.finalPainted++;}else{stats.finalCanceled++;stats.discarded++;}}
    else if(accepted===true)stats.painted++;else stats.discarded++;}
    catch{fail('commit failed');return;}touch();onBounds?.('frame');
   };
   w.onerror=()=>fail('worker unavailable');w.onmessageerror=()=>fail('worker message');touch();return true;
  }catch{worker=null;disabledUntil=performance.now()+1000;return false;}
 }
 const sumRemote=()=>Object.values(remote).reduce((a,b)=>a+b,0);
 function validMemory(m){const caps={sourceBytes:base.byteLength,tileBytes:PREVIEW_TILE_CAP*PREVIEW_TILE_BYTES,geometryBytes:FINAL_MAX_PIXELS*32,imageBytes:FINAL_MAX_PIXELS*4,scarBytes:513**2*5*4};return !!m&&Object.keys(m).length===5&&Object.entries(caps).every(([k,n])=>Number.isSafeInteger(m[k])&&m[k]>=0&&m[k]<=n);}

 function assets(coarse,fine){
  const next=[coarse,fine],count=coarse.filter(Boolean).length+fine.filter(Boolean).length;if(count>PREVIEW_TILE_CAP)return null;
  const changes=[];let copied=0;for(let l=0;l<2;l++)for(let i=0;i<next[l].length;i++)if(next[l][i]!==mirrors[l][i]){const data=next[l][i];if(data&&(!(data instanceof Uint8Array)||data.byteLength!==PREVIEW_TILE_BYTES))throw Error('preview tile length');changes.push({level:l,id:i,data});copied+=data?.byteLength||0;}
  const first=baseSent?null:base;copied+=first?.byteLength||0;
  return {changes,base:first,mw,mh,copied,next:next.map(x=>x.slice()),count};
 }
 function post(message,a){const t=performance.now();worker.postMessage({...message,base:a.base,mw:a.mw,mh:a.mh,changes:a.changes});
  if(onTrace())performance.measure('q246:asset-copy',{start:t,end:performance.now()});baseSent=true;mirrors=a.next;mirrorBytes=a.count*PREVIEW_TILE_BYTES;stats.copyBytes+=a.copied;stats.peakMirrorBytes=Math.max(stats.peakMirrorBytes,mirrorBytes);pendingCopyBytes=a.copied;stats.peakExplicitBytes=Math.max(stats.peakExplicitBytes,sumRemote()+pendingCopyBytes);touch();}
 function warm(coarse,fine){if(active||syncPending)return;const a=assets(coarse,fine);if(!a){terminate('mirror cap');return;}if(!ensure())return;if(!a.base&&!a.changes.length)return;
  try{syncPending=true;post({type:'sync'},a);stats.syncs++;jobTimer=setTimeout(()=>{if(syncPending){stats.timeouts++;fail('slow sync');}},PREVIEW_TIMEOUT_MS);}catch{fail('sync failed');}
 }
 function submit(input,coarse,fine){
  if(active||syncPending)return 'busy';if(input.final&&(!Number.isInteger(input.w)||!Number.isInteger(input.h)||input.w<1||input.h<1||input.w*input.h>FINAL_MAX_PIXELS||Math.max(input.w,input.h)>FINAL_MAX_EDGE)){stats.finalFallback++;return false;}const a=assets(coarse,fine);if(!a){stats.fallback++;terminate('mirror cap');return false;}if(!ensure()){stats.fallback++;return false;}
  const j={id:++id,started:performance.now(),input};active=j;stats.submitted++;if(input.final)stats.finalSubmitted++;
  try{post({type:'frame',id:j.id,input},a);jobTimer=setTimeout(()=>{if(active===j){stats.timeouts++;fail(input.final?'slow final':'slow preview');}},input.final?FINAL_TIMEOUT_MS:PREVIEW_TIMEOUT_MS);return 'submitted';}
  catch{stats.fallback++;fail('post failed');return false;}
 }
 return {warm,submit,terminate,matchesTiles:(coarse,fine)=>[coarse,fine].every((v,k)=>v.every((t,i)=>t===mirrors[k][i])),recordFinalCommit:()=>stats.finalPainted++,recordFinalCancel:()=>stats.finalCanceled++,get finalActive(){return !!active?.input.final;},get active(){return !!active;},get available(){return !!worker;},stats(){return {...stats,active:!!active,syncPending,worker:!!worker,mirrorBytes,pendingCopyBytes,remote:{...remote},extraBytes:sumRemote()+pendingCopyBytes,conservativeExtraWithMirrors:sumRemote()+pendingCopyBytes+mirrorBytes,tileCap:PREVIEW_TILE_CAP,maxEdge:PREVIEW_MAX_EDGE,timeoutMs:PREVIEW_TIMEOUT_MS}}};
}
