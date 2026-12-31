import {OpticalClient,browserFactory,bounds} from './client.mjs';
import {run} from '../Q-142/optical.mjs';
import {check} from '../Q-142/check.mjs';
const go=document.querySelector('#go'),out=document.querySelector('#result'),ball=document.querySelector('#ball'),Q=new URL('../Q-142/',import.meta.url),workerUrl=new URL('browser-worker.mjs',Q);
const hex=bytes=>Array.from(new Uint8Array(bytes),v=>v.toString(16).padStart(2,'0')).join(''),sha=async b=>hex(await crypto.subtle.digest('SHA-256',b));
const pause=ms=>new Promise(r=>setTimeout(r,ms)),median=a=>percentile(a,.5),percentile=(a,p)=>a.length?[...a].sort((a,b)=>a-b)[Math.min(a.length-1,Math.floor(p*(a.length-1)))]:null;
const metrics=a=>({count:a.length,median:median(a),p95:percentile(a,.95),max:a.length?Math.max(...a):null,over32:a.filter(v=>v>32).length,over50:a.filter(v=>v>50).length});
const loading=new Map();
async function fetchVerified(meta,packMap){
 const pack=packMap.get(meta.pack);if(!pack)throw Error('missing fixture pack');
 if(!loading.has(pack.file))loading.set(pack.file,(async()=>{
  const response=await fetch(new URL(pack.file,Q));if(!response.ok)throw Error('fixture HTTP '+response.status);
  const b=await response.arrayBuffer();if(b.byteLength!==pack.bytes||await sha(b)!==pack.sha256)throw Error('fixture SHA');
  return pack.gzip?await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer():b
 })());
 const raw=await loading.get(pack.file),x=raw.slice(meta.offset,meta.offset+meta.bytes);if(x.byteLength!==meta.bytes||await sha(x)!==meta.sha256)throw Error('array SHA');return new Float64Array(x)
}
async function reject(p,text){try{await p}catch(e){if(!String(e.message).includes(text))throw e;return e.message}throw Error('unexpected acceptance')}
async function frameProbe(label,task){
 if(document.visibilityState!=='visible')throw Error('foreground visibility required');
 const frames=[],timer=[],long=[],started=performance.now();let active=true,prior=null,hidden=false,next=started+16;
 const visibility=()=>{if(document.visibilityState!=='visible')hidden=true};document.addEventListener('visibilitychange',visibility);
 const raf=t=>{if(!active)return;if(prior!==null)frames.push(t-prior);prior=t;ball.style.transform='translateX('+Math.round(100+100*Math.sin(t/300))+'px)';requestAnimationFrame(raf)};requestAnimationFrame(raf);
 const tick=()=>{if(!active)return;const now=performance.now();timer.push(Math.max(0,now-next));next=now+16;setTimeout(tick,16)};setTimeout(tick,16);
 let observer=null;if(PerformanceObserver.supportedEntryTypes?.includes('longtask')){observer=new PerformanceObserver(list=>{for(const e of list.getEntries())if(e.startTime>=started)long.push(e.duration)});observer.observe({entryTypes:['longtask']})}
 let data;try{await pause(50);data=await task();await pause(100);if(observer)long.push(...observer.takeRecords().filter(e=>e.startTime>=started).map(e=>e.duration))}
 finally{active=false;observer?.disconnect();document.removeEventListener('visibilitychange',visibility)}
 if(hidden||document.visibilityState!=='visible')throw Error('visibility changed during measured window');
 return {label,elapsed:performance.now()-started,frames:metrics(frames),timerDelay:metrics(timer),longTasks:observer?metrics(long):null,data}
}
go.onclick=async()=>{
 go.disabled=true;let c;try{
 const manifest=await (await fetch(new URL('manifest.json',Q))).json(),map=new Map(manifest.packs.map(v=>[v.file,v])),table=Object.fromEntries(await Promise.all(Object.entries(manifest.table).map(async([k,v])=>[k,await fetchVerified(v,map)]))),meta=manifest.cases.filter(c=>c.kind==='q136'),refs=await Promise.all(meta.map(async x=>({name:x.name,input:await fetchVerified(x.input,map),reference:await fetchVerified(x.output,map),flags:x.flags})));
 loading.clear();const report={scope:'Q148 isolated actual published Q142 optical worker, foreground browser benchmark; not IX',userAgent:navigator.userAgent,bounds,tests:[],stages:[],probes:[]};
 c=new OpticalClient(browserFactory(workerUrl),table,manifest.constants,10000);
 await c.start();for(const f of refs){const a=f.input.slice(),p=c.submit(a,f.flags);if(a.byteLength!==0)throw Error('input not detached');const v=await p;report.stages.push({name:f.name,workerMs:v.ms,parity:check(new Float64Array(v.out),f.reference,f.input[15])})}
 const f=refs[0],x=f.input.slice(),p=c.submit(x,f.flags),busy=f.input.slice();report.tests.push({name:'one-inflight',error:await reject(c.submit(busy,f.flags),'busy'),inputStillOwned:busy.byteLength===f.input.byteLength});await p;
 const invalid=f.input.slice();invalid[0]=NaN;report.tests.push({name:'actual worker invalid then retry',error:await reject(c.submit(invalid,f.flags),'finite optical input')});check(new Float64Array((await c.submit(f.input.slice(),f.flags)).out),f.reference,f.input[15]);
 const ap=c.submit(f.input.slice(),f.flags),old=c.stats().accepted;c.abort('superseded');report.tests.push({name:'actual browser terminate + restart',error:await reject(ap,'superseded')});await c.start();const retry=await c.submit(f.input.slice(),f.flags);check(new Float64Array(retry.out),f.reference,f.input[15]);if(c.stats().accepted!==old+1)throw Error('cancelled job committed');
 // Explicitly identical work count and refs. Baseline idle elapsed is based on
 // measured worker passes; main sync control intentionally competes with rAF.
 const rounds=24,selected=refs[0];for(let i=0;i<3;i++){
  const worker=async()=>{const t=[];for(let j=0;j<rounds;j++){const f=refs[j%refs.length],a=performance.now(),b=await c.submit(f.input.slice(),f.flags);check(new Float64Array(b.out),f.reference,f.input[15]);t.push({wall:performance.now()-a,worker:b.ms})}return t};
  const main=async()=>{const t=[];for(let j=0;j<rounds;j++){await pause(0);const f=refs[j%refs.length],a=performance.now(),b=run(f.input,'q136',f.flags,table,manifest.constants,[],64);check(b.out,f.reference,f.input[15]);t.push(performance.now()-a)}return t};
  const order=i===1?['main','worker']:['worker','main'];let workerElapsed=0;
  for(const name of order){out.textContent='Foreground probe '+(i+1)+'/3: '+name;const e=await frameProbe(name,name==='worker'?worker:main);report.probes.push(e);if(name==='worker')workerElapsed=e.elapsed}
  report.probes.push(await frameProbe('idle-baseline',()=>pause(Math.max(0,workerElapsed-150))));
 }
 // Browser heap API is optional nonstandard and not a worker isolate measure.
 report.mainMemory=performance.memory?{usedJSHeapSize:performance.memory.usedJSHeapSize,totalJSHeapSize:performance.memory.totalJSHeapSize,jsHeapSizeLimit:performance.memory.jsHeapSizeLimit,scope:'main process performance.memory, not worker RSS'}:null;
 report.stats=c.stats();c.close();report.complete=true;window.result=report;out.textContent=JSON.stringify(report,null,2);
 }catch(e){c?.close();window.result={error:String(e)};out.textContent=String(e)}finally{loading.clear();go.disabled=false}
};
