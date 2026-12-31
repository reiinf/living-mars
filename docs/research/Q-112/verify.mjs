import assert from 'node:assert/strict';import {createHash} from 'node:crypto';import {readFile,writeFile} from 'node:fs/promises';import {Worker} from 'node:worker_threads';
import * as old from '../Q-64/model.mjs';import * as fast from './model.mjs';import {raster} from './preview.mjs';
let tests=0,worst={massResidual:0,PEResidual:0};const ck=(x,msg)=>{assert.ok(x,msg);tests++;};
const sha=a=>createHash('sha256').update(ArrayBuffer.isView(a)?new Uint8Array(a.buffer,a.byteOffset,a.byteLength):new Uint8Array(a)).digest('hex');
const eq=(a,b,k)=>{assert.deepStrictEqual(a,b,k);tests++;};
const raw=(b)=>b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength);
let seed=1124;function u(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32;}
function between(a,b){return a+(b-a)*u();}
let randomCases=0;
function test(x,opts,settings){
 const a=new old.Solver(x,opts).run(settings),b=new fast.Solver(x,opts).run(settings);
 ck(sha(a.final)===sha(b.final),'heldout bytes');eq(a.rows,b.rows,'heldout ledger rows');eq(a.pruning,b.pruning,'heldout pruning');eq(a.steps,b.steps,'heldout steps');eq(a.transfers,b.transfers,'heldout transfer count');eq(a.core_typed_array_bytes,b.core_typed_array_bytes,'owned core bytes');
 ck(sha(raster(a.final,x.area))===sha(raster(b.final,x.area)),'display parity');
 const m0=a.final.reduce((s,n)=>s+n,0),m1=x.initial.reduce((s,n)=>s+n,0);
 ck(Math.abs(m0-m1)<=2e-10*Math.max(1,m1),'heldout independent mass balance');
 for(const r of a.rows){worst.massResidual=Math.max(worst.massResidual,Math.abs(r.volume_residual_m3));worst.PEResidual=Math.max(worst.PEResidual,Math.abs(r.PE_residual_J));ck(Math.abs(r.volume_residual_m3)<=2e-10*Math.max(1,m1),'heldout recorded mass');ck(Number.isFinite(r.PE_residual_J),'heldout finite PE');}
 randomCases++;
}
for(let j=0;j<320;j++){
 const rows=j%4+1,cols=j%5+2,N=rows*cols;const valid=new Uint8Array(N);
 const z=Float64Array.from({length:N},()=>between(-10,30)),area=Float64Array.from({length:N},()=>10**between(-2,4)),initial=new Float64Array(N);
 for(let i=0;i<N;i++){valid[i]=i===0||u()>.1?1:0;initial[i]=valid[i]&&u()>.35?area[i]*10**between(-8,1):0;}
 const x={rows,cols,dy:between(.3,40),z,area,dx:Float64Array.from({length:rows},()=>between(.3,40)),valid,initial,mask:Uint8Array.from({length:N},()=>u()>.2?1:0)};
 const dt=10**between(-3,1),opts={nu:between(1e-7,1e-4),n:between(.005,.2),g:between(1,12),mobile:j%8!==0};
 test(x,opts,{duration:dt*(j%9+1.4),dt,record:j%4+1});
}
const V=(a)=>Float64Array.from(a);
for(const [z,A,v] of [
 [[0,0],[1,1],[0.,0.]],
 [[0,1],[1,1],[1.,0.]], // exact sill
 [[0,1],[1,1],[1.+Number.EPSILON,0.]], // one ULP overtopping
 [[1,0],[1,1],[0.,1.+Number.EPSILON]], // reflected
 [[0,0],[1e8,1e8],[1000,1000+1e-9]], // tiny head and large area
 [[0,5,0],[1.,2.,3.],[20.,0.,0.]], [[0,-3,1],[2.,3.,1.],[0,30,0]]
]){
 const N=z.length,x={rows:1,cols:N,dy:1.,z:V(z),area:V(A),dx:V([1]),initial:V(v),mask:new Uint8Array(N).fill(1)};
 test(x,{}, {dt:.031,duration:1.75,record:4});test(x,{mobile:false},{dt:.031,duration:1.75,record:4});
}
// Full archived actual data from benchmark; compare binary to Q52 references,
// preview independent reconstruction, count ledgers and timings.
const B=JSON.parse(await readFile('benchmark.json','utf8')),dataDir=process.argv[2]||'/tmp/q112-fixtures';
for(const [site,d] of Object.entries(B.sites)){
 const fixture=raw(await readFile(dataDir+'/'+site+'.bin'));const x=old.unpack(fixture),f=new Float64Array(raw(await readFile(site+'-final.bin'))),p=new Uint8ClampedArray(raw(await readFile(site+'-rgba.bin')));
 ck(sha(f)===sha(x.reference),'actual Q52 reference cells');ck(d.final_bytes===f.byteLength&&d.rgba_bytes===p.byteLength&&d.fixture_bytes===fixture.byteLength,'typed storage');
 ck(sha(p)===sha(raster(f,x.area)),'independent recompute preview');
 for(let i=0;i<x.area.length;i++){
  const h=f[i]/x.area[i],c=Math.min(255,Math.floor(255*Math.log1p(h)/Math.log(2)));
  ck(p[4*i]===Math.floor(c/4)&&p[4*i+1]===Math.floor(.7*c)&&p[4*i+2]===c&&p[4*i+3]===(h>0?255:0),'display RGBA');
 }
 const all=[...d.baseline,...d.candidate,d.worker];ck(d.baseline.length===3&&d.candidate.length===3,'matched triplicates');
 for(const r of all){
  ck(r.final_sha256===sha(f)&&r.rgba_sha256===sha(p)&&r.unequal_cells===0&&r.field_L1_m3===0&&r.field_Linf_m3===0,'actual byte hashes and comparisons');
  eq(r.rows,d.baseline[0].rows,'all rows');eq(r.steps,d.baseline[0].steps,'steps');eq(r.transfers,d.baseline[0].transfers,'transfers');eq(r.pruning,d.baseline[0].pruning,'prune');eq(r.core_typed_array_bytes,d.baseline[0].core_typed_array_bytes,'core typed bytes');
 }
 ck(d.profile.positiveFluxCalls>=d.profile.powCalls&&d.profile.powCalls>=d.profile.positiveFaces,'profile range');eq(d.profile.eliminatedPowCalls,d.profile.positiveFluxCalls-d.profile.powCalls,'profile count');
 ck(Math.abs(d.profile.eliminatedFraction-(1-d.profile.powCalls/d.profile.positiveFluxCalls))<1e-15,'profile fraction');
 ck(d.worker.input_detached===true&&d.worker.ownership.final_sender_bytes===0&&d.worker.ownership.rgba_sender_bytes===0&&d.worker.progress===7,'worker transfer and progress');
 ck(d.echo.clone.length===48&&d.echo.transfer.length===48&&d.echo.clone.every(n=>n>0)&&d.echo.transfer.every(n=>n>0),'echo sample counts');
 ck(d.preview_repeats_ms.length===64&&d.preview_repeats_ms.every(n=>n>0),'preview sample counts');
}
// Actual worker guards: tampered fixture and unknown site; terminate mid progress
// (first progress emitted at t=0); create fresh worker for valid echo.
function create(){return new Worker(new URL('./worker-node-shim.mjs',import.meta.url));}
async function message(w,data,transfer=[]){return new Promise((resolve,reject)=>{w.once('message',resolve);w.once('error',reject);w.postMessage(data,transfer);});}
let w=create();try{
 let r=await message(w,{kind:'solve',site:'bad',fixture:new ArrayBuffer(24)});ck(r.kind==='error'&&r.message.includes('unknown fixture'),'bad fixture rejected');
}finally{await w.terminate();}
w=create();try{
 const b=raw(await readFile(dataDir+'/hellas.bin'));new Uint8Array(b)[20]^=1;
 const r=await message(w,{kind:'solve',site:'hellas',fixture:b},[b]);ck(r.kind==='error'&&r.message.includes('hash mismatch')&&b.byteLength===0,'tamper reject');
}finally{await w.terminate();}
w=create();const b=raw(await readFile(dataDir+'/hellas.bin'));const first=await message(w,{kind:'solve',site:'hellas',fixture:b},[b]);ck(first.kind==='progress'&&first.row.time_s===0&&b.byteLength===0,'active cancellable');await w.terminate();
w=create();try{const f=V([1,2]),p=new Uint8ClampedArray(8).fill(1);const r=await message(w,{kind:'echo',final:f,rgba:p,transfer:true},[f.buffer,p.buffer]);ck(r.kind==='echo'&&r.final[1]===2&&r.rgba[7]===1&&f.byteLength===0&&p.byteLength===0,'fresh transfer after cancel');}finally{await w.terminate();}
await writeFile('verification.json',JSON.stringify({assertions:tests,heldoutCases:randomCases,worst,benchmark_sha:sha(await readFile('benchmark.json')),candidate_sha:sha(await readFile('model.mjs')),q64_sha:sha(await readFile('../Q-64/model.mjs')),browser_status_sha:sha(await readFile('browser-status.json'))},null,2)+'\n');
console.log(tests,randomCases,worst);
