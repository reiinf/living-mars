import fs from 'node:fs';import path from 'node:path';import {fileURLToPath} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';import {Worker} from 'node:worker_threads';
import {OpticalClient,bounds} from './client.mjs';import {check} from '../Q-142/check.mjs';
const dir=path.dirname(fileURLToPath(import.meta.url)),Q=path.resolve(dir,'../Q-142'),M=JSON.parse(fs.readFileSync(path.join(Q,'manifest.json'))),R=JSON.parse(fs.readFileSync(path.join(Q,'worker-packs.json')));const sha=b=>createHash('sha256').update(b).digest('hex');
const sources={};function load(meta){let f=path.join(Q,meta.pack||meta.file),data=fs.readFileSync(f);sources[path.basename(f)]=sha(data);if(meta.pack?.endsWith('.gz'))data=gunzipSync(data);if(meta.pack)data=data.subarray(meta.offset,meta.offset+meta.bytes);if(data.length!==meta.bytes||sha(data)!==meta.sha256)throw Error('fixture identity '+meta.file);return data}
function arr(m){let b=load(m);return new Float64Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength))}
let checks=0;const ck=(b,k)=>{if(!b)throw Error(k);checks++};
for(const m of M.packs){const b=fs.readFileSync(path.join(Q,m.file));ck(sha(b)===m.sha256&&b.length===m.bytes,'fixture pack sha')}
const table=Object.fromEntries(Object.entries(M.table).map(([k,v])=>[k,arr(v)])),cases=M.cases.filter(c=>c.kind==='q136'),refs=cases.map(c=>({name:c.name,input:arr(c.input),out:arr(c.output),flags:c.flags,dt:arr(c.input)[15]}));
const oldOutput=Object.fromEntries(cases.map(c=>{const p=R.find(r=>r.name===c.name),m=p.arrays.find(v=>v.file===c.name+'-js.bin');return[c.name,arr(m)]}));
const ports=[];let current=null;let live=0,maxLive=0;
function nodeFactory(){
 const w=new Worker(new URL('../Q-142/node-worker.mjs',import.meta.url));let callback,err,closed=false,posted=null,last=null;
 const p={w,post(m,t){posted={id:m.id,type:m.type};w.postMessage(m,t)},subscribe(m,e){callback=m;err=e;w.on('message',x=>{last=x;m(x)});w.on('error',e);w.on('messageerror',e);w.on('exit',code=>{live--;if(!closed)e(new Error('unexpected worker exit '+code))})},terminate(){closed=true;return w.terminate()},forceCrash(){return w.terminate()},inject(m){callback(m)},get posted(){return posted},get last(){return last}};
 live++;maxLive=Math.max(maxLive,live);ports.push(p);current=p;return p
}
const c=new OpticalClient(nodeFactory,table,M.constants,10000),report={scope:'Actual Node Worker using published Q142 worker module and frozen data. Fault injection identified separately.',bounds,tests:[],cases:[],memory:[],workerStarts:[]};
async function reject(p,match){let error;try{await p}catch(e){error=e.message}ck(typeof error==='string'&&error.includes(match),'expected rejection '+match+' got '+error);return error}
async function start(){let t=performance.now();const a=await c.start();ck(a.ok&&a.tableBytes===bounds.tableBytes&&c.state==='ready','worker initialized');report.workerStarts.push(performance.now()-t)}
async function run(f,sampleMemory=false,chunk=64){
 const a=f.input.slice(),t=performance.now(),p=c.submit(a,f.flags,chunk,{sampleMemory});ck(a.byteLength===0,'input detached');const b=await p,y=new Float64Array(b.out);ck(y.length===f.out.length,'return length');const parity=check(y,f.out,f.dt);ck(y.every((v,i)=>Object.is(v,oldOutput[f.name][i])),'exact Q142 Node bytes');ck(c.state==='ready','ready after accepted');
 return {name:f.name,workerMs:b.ms,threadCPUms:b.threadCPUms,wallMs:performance.now()-t,parity,sha256:sha(Buffer.from(y.buffer)),memoryBefore:b.memoryBefore,sampledPeak:b.sampledPeak}
}
await start();
for(const f of refs){const runs=[];for(let i=0;i<3;i++)runs.push(await run(f,false));const m=await run(f,true,1);report.cases.push({name:f.name,runs,chunk1:m,byteIdentical:true})}
const f=refs[0],x=f.input.slice(),p=c.submit(x,f.flags),busy=f.input.slice();ck(x.byteLength===0,'busy test transfer');const busyErr=await reject(c.submit(busy,f.flags),'busy');ck(busy.byteLength===f.input.byteLength,'busy caller ownership');await p;report.tests.push({name:'one-inflight',error:busyErr,unpostedBufferOwned:true});
for(const k of ['oversize','subarray','shared','chunk-invalid']){
 const a=k==='oversize'?new Float64Array(321*16):k==='subarray'?new Float64Array(32).subarray(0,16):k==='shared'?new Float64Array(new SharedArrayBuffer(16*8)):f.input.slice();const bytes=a.byteLength;
 const e=await reject(c.submit(a,f.flags,k==='chunk-invalid'?65:64),k==='chunk-invalid'?'controls':'snapshot');ck(a.byteLength===bytes,'local invalid not detached');report.tests.push({name:k,error:e,unpostedBufferOwned:true})
}
const bad=f.input.slice();bad[0]=NaN;const invalid=await reject(c.submit(bad,f.flags),'finite optical input');ck(bad.byteLength===0&&c.state==='ready','remote invalid atomically rejected, ready');await run(f);report.tests.push({name:'worker finite refusal + recovery',error:invalid,recovered:true});
const same=current,priorSame=same.last,samePending=c.submit(f.input.slice(),f.flags),sameBefore=c.stats();same.inject(priorSame);ck(c.stats().accepted===sameBefore.accepted&&c.stats().pending===1,'same-generation wrong id ignored');const sameGood=await samePending;check(new Float64Array(sameGood.out),f.out,f.dt);report.tests.push({name:'synthetic same-generation delayed prior id',staleDiscarded:true});
const old=current,staleData=old.last,initial=c.stats(),ab=f.input.slice(),ap=c.submit(ab,f.flags);c.abort('superseded');const abort=await reject(ap,'superseded');ck(c.state==='idle'&&ab.byteLength===0,'abort idle');await start();
// Inject a previously captured actual result through old generation callback AFTER new start.
const pending=f.input.slice(),np=c.submit(pending,f.flags),before=c.stats();old.inject(staleData);ck(c.stats().accepted===before.accepted&&c.stats().pending===1,'old result cannot commit new job');const good=await np;check(new Float64Array(good.out),f.out,f.dt);ck(c.stats().stale>before.stale,'stale generation counted');report.tests.push({name:'actual immediate terminate + restart + synthetic stale replay',error:abort,oldAccepted:initial.accepted,newAccepted:c.stats().accepted,staleDiscarded:true});
const crashed=current,cr=f.input.slice(),cp=c.submit(cr,f.flags);await crashed.forceCrash();const crashErr=await reject(cp,'worker failed');ck(c.state==='failed','fatal unexpected real worker exit');await start();await run(f);report.tests.push({name:'actual unexpected worker termination + recovery',error:crashErr,recovered:true});
const wrong=current,wr=f.input.slice(),wp=c.submit(wr,f.flags);wrong.inject({id:wrong.posted.id,ok:true,ms:0,out:new ArrayBuffer(8),diagnostics:new ArrayBuffer(0)});const wrongErr=await reject(wp,'wrong or nonfinite result');ck(c.state==='failed','bad response fault');await start();await run(f);report.tests.push({name:'synthetic corrupt current-id result + recovery',error:wrongErr,recovered:true});
// Real worker repeatedly canceled/restarted; all jobs retained at most one.
// Await termination between cycles for explicit memory sample; client API may
// initiate restart while old worker is still asynchronously exiting, bounded
// outstanding count measured separately, not a resident memory guarantee.
for(let i=0;i<12;i++){
 const stale=current,a=refs[i%refs.length],p=c.submit(a.input.slice(),a.flags);c.abort('cycle cancel');await reject(p,'cycle cancel');await start();await run(a,true);
 if(global.gc)global.gc();report.memory.push({iteration:i,rss:process.memoryUsage().rss,heapUsed:process.memoryUsage().heapUsed,arrayBuffers:process.memoryUsage().arrayBuffers,liveWorkers:live,pending:c.stats().pending})
}
const final=c.stats();ck(final.maxPending===1&&final.pending===0,'one pending bound');c.close();await current.terminate();ck(c.state==='idle'&&maxLive===1&&live===0,'closed and serialized retirement');report.stats=final;report.workerCounts={maxLive,finalLive:live};
const timeoutClient=new OpticalClient(()=>({subscribe(){},post(m,t){structuredClone(m,{transfer:t})},terminate(){}}),table,M.constants,30);const timeout=await reject(timeoutClient.start(),'timeout');ck(timeoutClient.state==='failed','timeout terminal');report.tests.push({name:'synthetic silent transport deadline',error:timeout,recoveredByDesign:true});
let resolveRetire,created=0;const slow=new OpticalClient(()=>{created++;return {subscribe(){},post(m,t){structuredClone(m,{transfer:t})},terminate(){return new Promise(r=>resolveRetire=r)}}},table,M.constants,30);const started=slow.start();await reject(started,'timeout');const waiting=slow.start();const retirement=await reject(waiting,'retirement timeout');ck(slow.state==='failed'&&created===1,'stalled retirement fail closed');resolveRetire();report.tests.push({name:'synthetic stalled retirement does not allocate another worker',error:retirement,failClosed:true,created});
report.checks=checks;report.sources=sources;report.runtime=process.version;report.maxRSSKiB=process.resourceUsage().maxRSS;fs.writeFileSync(path.join(dir,'node-lifecycle.json'),JSON.stringify(report,null,2)+'\n');console.log(checks,report.tests,report.workerCounts,report.stats);
