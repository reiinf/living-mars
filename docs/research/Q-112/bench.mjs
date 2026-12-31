import {readFile,writeFile} from 'node:fs/promises';import {createHash} from 'node:crypto';import {fileURLToPath} from 'node:url';import {join,dirname} from 'node:path';import {Worker} from 'node:worker_threads';
import * as old from '../Q-64/model.mjs';import * as fast from './model.mjs';import * as profile from './profile-model.mjs';import {raster} from './preview.mjs';
const dir=process.argv[2]||'/tmp/q112-fixtures',outFile=process.argv[3]||'benchmark.json';
const exp={
 valles:{fixture:'6c9fd0042d67b1906bd414dc3d6a14e2417d08fe9c78c73e710eb780d29545f9',final:'d5854e4c08ffb3a711dddd0a260d78258d7c61a2854f3d17371136c82f7c294a'},
 hellas:{fixture:'4814e582488095f4b745c1e185a796200ec54ee91d391b4e2771d70f8c20a039',final:'06491f3169ecffb0781f1489d8dc0eed2ce88178d390c21cd046e4983236fa68'}
};
const sha=a=>createHash('sha256').update(ArrayBuffer.isView(a)?new Uint8Array(a.buffer,a.byteOffset,a.byteLength):new Uint8Array(a)).digest('hex');
const eq=(a,b,k)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error('mismatch '+k);};
const sleep=ms=>new Promise(r=>setTimeout(r,ms));
async function withTicks(fn){
 const gaps=[];let last=performance.now();
 const t=setInterval(()=>{const now=performance.now();gaps.push(now-last);last=now;},25);
 await sleep(30);gaps.length=0;last=performance.now();
 const start=performance.now();let result;
 try{result=await fn();const work_ms=performance.now()-start;await sleep(35);
 return {result,work_ms,timer_ticks:gaps.filter((_,i)=>i<gaps.length-1).length,timer_max_gap_ms:Math.max(...gaps,0)};
 }finally{clearInterval(t);}
}
async function rawsite(site){const b=await readFile(join(dir,site+'.bin'));let raw=b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength);if(sha(raw)!==exp[site].fixture)throw Error('fixture hash');return raw;}
function exact(run,x,site){
 if(sha(run.final)!==exp[site].final)throw Error('reference hash');
 const cmp=old.compare(run,x.reference,x.initial,x.mask);if(cmp.unequal_cells||cmp.field_L1_m3!==0||cmp.field_Linf_m3!==0)throw Error('Q52 mismatch');return cmp;
}
function direct(mod,x,site){
 const cpuStart=process.cpuUsage(),start=performance.now();
 const p0=performance.now();const s=new mod.Solver(x);const prep_ms=performance.now()-p0;
 const r=s.run(),cmp=exact(r,x,site);
 const t=performance.now(),rgba=raster(r.final,x.area),preview_ms=performance.now()-t;
 const cpu=process.cpuUsage(cpuStart);
 return {r,rgba,result:{seconds:r.seconds,prep_ms,preview_ms,outer_ms:performance.now()-start,cpu_ms:(cpu.user+cpu.system)/1000,rows:r.rows,steps:r.steps,transfers:r.transfers,pruning:r.pruning,core_typed_array_bytes:r.core_typed_array_bytes,final_sha256:sha(r.final),rgba_sha256:sha(rgba),...cmp}};
}
function make(){return new Worker(new URL('./worker-node-shim.mjs',import.meta.url));}
async function worker(site,input){
 const w=make();let progress=0,m,ownership;let detached=false;
 try{
  await new Promise((resolve,reject)=>{
   w.on('error',reject);w.on('message',r=>{
    if(r.kind==='progress')progress++;
    else if(r.kind==='done')m=r;
    else if(r.kind==='ownership')ownership=r;
    else if(r.kind==='error')reject(Error(r.message));
    if(m&&ownership)resolve();
   });
   w.postMessage({kind:'solve',site,fixture:input},[input]);detached=input.byteLength===0;
  });
  if(!detached||ownership.final_sender_bytes!==0||ownership.rgba_sender_bytes!==0)throw Error('transfer ownership');
  if(sha(m.final)!==exp[site].final||sha(m.final)!==m.result.final_sha256||sha(m.rgba)!==m.result.rgba_sha256)throw Error('worker payload hash');
  return {...m,progress,detached,ownership};
 }finally{await w.terminate();}
}
async function echoRoundtrip(site,f,p){
 const w=make(),out={clone:[],transfer:[]};let waits=[];
 const send=(a,b,transfer)=>new Promise((resolve,reject)=>{
  const t=performance.now();w.once('error',reject);w.once('message',r=>{if(r.kind!=='echo')reject(Error('echo'));else resolve({ms:performance.now()-t,r});});
  w.postMessage({kind:'echo',final:a,rgba:b,transfer},transfer?[a.buffer,b.buffer]:[]);
  if(transfer&&(a.buffer.byteLength||b.buffer.byteLength))reject(Error('not detached'));
  if(!transfer&&(!a.buffer.byteLength||!b.buffer.byteLength))reject(Error('clone detached'));
 });
 try{
  // Discard warm-up then alternate. Each transfer reuses its returned buffer;
  // clone retains its original; not repeatedly allocating test payloads.
  let a=f.slice(),b=p.slice();const warm=await send(a,b,true);a=warm.r.final;b=warm.r.rgba;
  for(let i=0;i<96;i++){
   const k=i%2?'transfer':'clone';const r=await send(a,b,k==='transfer');
   if(r.r.final.length!==f.length||r.r.rgba.length!==p.length)throw Error('echo shape');
   if(i%16===0&&(sha(r.r.final)!==sha(f)||sha(r.r.rgba)!==sha(p)))throw Error('echo data');
   if(k==='transfer'){a=r.r.final;b=r.r.rgba;}
   out[k].push(r.ms);w.removeAllListeners('error');
  }
  if(sha(a)!==sha(f)||sha(b)!==sha(p))throw Error('echo end');
 }finally{await w.terminate();}
 return out;
}
const results={runtime:process.version,v8:process.versions.v8,sites:{},note:'Node/V8 and actual worker module via worker_threads; not browser, no CPU throttling'};
for(const site of ['valles','hellas']){
 const raw=await rawsite(site),x=old.unpack(raw);
 const data={fixture_bytes:raw.byteLength,rows:x.rows,cols:x.cols,final_bytes:x.initial.byteLength,rgba_bytes:4*x.initial.length,baseline:[],candidate:[],profile:null,worker:null,echo:null,preview_repeats_ms:[]};
 let baseline=null,last=null;
 for(let j=0;j<3;j++){
  const methods=j%2?['candidate','baseline']:['baseline','candidate'];
  for(const meth of methods){
   const z=await withTicks(()=>direct(meth==='baseline'?old:fast,x,site));const {r,rgba,result}=z.result;
   if(!baseline)baseline={rows:r.rows,sha:sha(r.final),rgba:sha(rgba),steps:r.steps,transfers:r.transfers,pruning:r.pruning};
   eq(r.rows,baseline.rows,'rows');eq(sha(r.final),baseline.sha,'final sha');eq(sha(rgba),baseline.rgba,'preview sha');eq(r.steps,baseline.steps,'steps');eq(r.transfers,baseline.transfers,'transfers');eq(r.pruning,baseline.pruning,'prune');
   data[meth].push({...result,work_ms:z.work_ms,timer_ticks:z.timer_ticks,timer_max_gap_ms:z.timer_max_gap_ms});
   last={r,rgba};console.log(site,j,meth,r.seconds,sha(r.final),z.timer_max_gap_ms);
  }
  results.sites[site]=data;await writeFile(outFile,JSON.stringify(results,null,2)+'\n');
 }
 for(const k of Object.keys(profile.profile))profile.profile[k]=0;
 const p=direct(profile,x,site);eq(p.r.rows,baseline.rows,'profile rows');eq(sha(p.r.final),baseline.sha,'profile final');
 data.profile={...profile.profile,eliminatedPowCalls:profile.profile.positiveFluxCalls-profile.profile.powCalls,eliminatedFraction:1-profile.profile.powCalls/profile.profile.positiveFluxCalls,final_sha256:sha(p.r.final)};
 console.log(site,'profile',data.profile);
 const w=await withTicks(()=>worker(site,raw.slice(0)));
 eq(w.result.result.rows,baseline.rows,'worker rows');eq(w.result.result.final_sha256,baseline.sha,'worker field');eq(sha(w.result.rgba),baseline.rgba,'worker preview');
 data.worker={...w.result.result,progress:w.result.progress,ownership:w.result.ownership,input_detached:w.result.detached,work_ms:w.work_ms,timer_ticks:w.timer_ticks,timer_max_gap_ms:w.timer_max_gap_ms};
 // CPU generation of actual snapshot raster, no actual canvas/GPU paint.
 for(let i=0;i<64;i++){
  const st=performance.now();const rgba=raster(last.r.final,x.area);data.preview_repeats_ms.push(performance.now()-st);if(sha(rgba)!==baseline.rgba)throw Error('raster parity');
 }
 data.echo=await echoRoundtrip(site,last.r.final,last.rgba);
 await writeFile(join(dirname(outFile),site+'-final.bin'),new Uint8Array(last.r.final.buffer));
 await writeFile(join(dirname(outFile),site+'-rgba.bin'),last.rgba);
 await writeFile(outFile,JSON.stringify(results,null,2)+'\n');
}
console.log('Complete',outFile);
