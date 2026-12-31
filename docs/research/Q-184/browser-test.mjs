import {loadDerived,select,resultVector} from './selector.mjs';import {compare} from './check.mjs';import {Client} from './client.mjs';
const go=document.querySelector('#go'),out=document.querySelector('#result'),ball=document.querySelector('#ball'),pause=ms=>new Promise(r=>setTimeout(r,ms)),sha=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),v=>v.toString(16).padStart(2,'0')).join(''),metric=a=>{const s=[...a].sort((a,b)=>a-b);return{n:s.length,median:s.length?s[Math.floor(s.length/2)]:null,p95:s.length?s[Math.min(s.length-1,Math.floor(s.length*.95))]:null,max:s.length?s.at(-1):null,over32:s.filter(x=>x>32).length,over50:s.filter(x=>x>50).length}};
async function read(f){const q=await fetch(f.file);if(!q.ok)throw Error('HTTP '+f.file);let b=await q.arrayBuffer();if(b.byteLength!==f.bytes||await sha(b)!==f.sha256)throw Error('SHA '+f.file);if(f.gzip){b=await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();if(b.byteLength!==f.rawBytes||await sha(b)!==f.rawSHA)throw Error('raw fixture SHA')}return b}
function checkVector(v,ref,n,c){
 const x=new Float64Array(v.out),p=n*2,q=p+c,z=q+c;if(x.length!==ref.length||!v.partial||!v.missing)throw Error('not explicit partial');
 let missing=0;for(let i=0;i<x.length;i++){const exact=i<p&&i%2===0||i>=q&&i<z;if(exact?x[i]!==ref[i]:Math.abs(x[i]-ref[i])>3e-13*Math.abs(ref[i])+2e-15)throw Error('browser parity '+i);if(i>=q&&i<z)missing+=x[i]}
 if(missing!==v.missing)throw Error('fallback count')
}
async function probe(label,work){
 if(document.visibilityState!=='visible')throw Error('visible document required');const frames=[],long=[],timer=[];let active=true,prior=null,hidden=false,next=performance.now()+16,started=performance.now();
 const vis=()=>{if(document.visibilityState!=='visible')hidden=true};document.addEventListener('visibilitychange',vis);
 const raf=t=>{if(!active)return;if(prior!==null)frames.push(t-prior);prior=t;ball.style.transform='translateX('+Math.round(100+100*Math.sin(t/300))+'px)';requestAnimationFrame(raf)};requestAnimationFrame(raf);
 const tick=()=>{if(!active)return;const now=performance.now();timer.push(Math.max(0,now-next));next=now+16;setTimeout(tick,16)};setTimeout(tick,16);
 let ob=null;if(PerformanceObserver.supportedEntryTypes?.includes('longtask')){ob=new PerformanceObserver(list=>{for(const e of list.getEntries())if(e.startTime>=started)long.push(e.duration)});ob.observe({entryTypes:['longtask']})}
 let data;try{await pause(50);data=await work();await pause(100);if(ob)long.push(...ob.takeRecords().filter(e=>e.startTime>=started).map(e=>e.duration))}
 finally{active=false;ob?.disconnect();document.removeEventListener('visibilitychange',vis)}
 if(hidden||document.visibilityState!=='visible')throw Error('document hidden');return{label,elapsed:performance.now()-started,frames:metric(frames),longTasks:ob?metric(long):null,timerDelay:metric(timer),data}
}
go.onclick=async()=>{go.disabled=true;let cl;
 try{
  const man=await(await fetch('manifest.json')).json(),b=await read(man.derived),d=loadDerived(man,b),fixtures=[];for(const c of man.cases){const input=await read(c.input);for(const r of c.refs){if(r.method!=='q178')continue;fixtures.push({c,r,input,ref:new Float64Array(await read(r))})}}
  cl=new Client(()=>new Worker(new URL('browser-worker.mjs',import.meta.url),{type:'module'}));await cl.open(man,b);
  const report={scope:'actual local Chromium headless, visible DOM and CSS desktop viewport, not production/live Pages or phone hardware; selection only',userAgent:navigator.userAgent,visibility:document.visibilityState,viewport:[innerWidth,innerHeight],probes:[],stages:[],tests:[]};
  for(const f of fixtures){const buf=f.input.slice(),p=cl.select(buf,f.c.columns,f.r.method,f.r.mode);if(buf.byteLength!==0)throw Error('not transferred');const v=await p;checkVector(v,f.ref,f.c.rows,f.c.columns);report.stages.push({name:f.c.name,mode:f.r.mode,ms:v.ms,missing:v.missing})}
  const bad=new Float64Array(fixtures[0].input.slice());bad[1]=NaN;try{await cl.select(bad.buffer,fixtures[0].c.columns,'q178','finite');throw Error('accepted invalid')}catch(e){if(!String(e).includes('positive finite'))throw e;report.tests.push('invalid rejected')}
  const p=cl.select(fixtures[0].input.slice(),fixtures[0].c.columns,'q178','finite');cl.abort('superseded');try{await p;throw Error('accepted aborted')}catch(e){if(!String(e).includes('superseded'))throw e;report.tests.push('abort no stale result')}
  await cl.open(man,b);const ret=await cl.select(fixtures[0].input.slice(),fixtures[0].c.columns,'q178','finite');checkVector(ret,fixtures[0].ref,fixtures[0].c.rows,fixtures[0].c.columns);report.tests.push('restart correct');
  // Same actual input schedule and count, no direct Mie. Main branch yields
  // between stages, just as a cooperative UI might; worker posts transfers.
  const rounds=32;
  async function worker(){const t=[],cpu=[];for(let j=0;j<rounds;j++){const f=fixtures[j%fixtures.length],a=performance.now(),v=await cl.select(f.input.slice(),f.c.columns,f.r.method,f.r.mode);checkVector(v,f.ref,f.c.rows,f.c.columns);t.push(performance.now()-a);cpu.push(v.ms)}return{rounds,wall:metric(t),kernel:metric(cpu)}}
  async function main(){const t=[];for(let j=0;j<rounds;j++){await pause(0);const f=fixtures[j%fixtures.length],a=performance.now(),s=select(new Float64Array(f.input.slice()),f.c.columns,f.r.method,f.r.mode,d);compare(s,f.ref,f.c.rows,f.c.columns);t.push(performance.now()-a)}return{rounds,wall:metric(t)}}
  for(let i=0;i<3;i++){let workerElapsed=0;for(const kind of i===1?['main','worker']:['worker','main']){out.textContent='Probe '+(i+1)+' '+kind;const v=await probe(kind,kind==='worker'?worker:main);report.probes.push(v);if(kind==='worker')workerElapsed=v.elapsed}report.probes.push(await probe('idle',()=>pause(Math.max(0,workerElapsed-150))))}
  report.mainMemory=performance.memory?{usedJSHeapSize:performance.memory.usedJSHeapSize,totalJSHeapSize:performance.memory.totalJSHeapSize,scope:'headless main document memory API, not worker RSS'}:null;
  cl.close();report.complete=true;window.result=report;out.textContent=JSON.stringify(report,null,2)
 }catch(e){cl?.close();window.result={error:String(e)};out.textContent=String(e)}finally{go.disabled=false}
};
