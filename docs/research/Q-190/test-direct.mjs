import fs from 'node:fs';import crypto from 'node:crypto';import {Worker} from 'node:worker_threads';import {performance} from 'node:perf_hooks';import {Direct,limits} from './direct.mjs';
const dir='/tmp/q190-direct',native=JSON.parse(fs.readFileSync(new URL('native-results.json',import.meta.url)));const report={scope:'actual Q174 1828-row hybrid fallback, private exact quad inputs generated from pinned source; Node direct recurrence, not browser/Mie full atmosphere',node:process.version,limits,rows:[]};
function read(f){const b=fs.readFileSync(dir+'/'+f);return b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength)}
function call(w,m){return new Promise((resolve,reject)=>{const err=e=>{w.off('message',receive);reject(e)},receive=r=>{w.off('error',err);r.ok?resolve(r):reject(Error(r.error))};w.once('message',receive);w.once('error',err);w.postMessage(m,[m.input])})}
const w=new Worker(new URL('direct-worker.mjs',import.meta.url));let maxMoment=0,maxPoint=0,maxWeighted=0,checks=0;const follow=process.argv.includes('--follow');if(follow&&fs.existsSync(new URL('sample-results.json',import.meta.url))){const z=JSON.parse(fs.readFileSync(new URL('sample-results.json',import.meta.url)));report.rows=z.rows;maxMoment=z.maxMoment;maxPoint=z.maxPoint;maxWeighted=z.maxWeighted;checks=z.checks;}
try{
 for(let j=report.rows.length;j<(follow?84:native.rows.length);j++){
  let row;const stop=performance.now()+240000;while(!row){try{row=JSON.parse(fs.readFileSync(new URL('native-results.json',import.meta.url))).rows[j]}catch{}if(!row){if(performance.now()>stop)throw Error('native checkpoint timeout');await new Promise(r=>setTimeout(r,500))}}const r=row;
  const buf=read(r.id+'.bin'),h=crypto.createHash('sha256').update(new Uint8Array(buf)).digest('hex');if(h!==r.inputSHA)throw Error('input hash');
  const cpu=process.cpuUsage(),start=performance.now(),rssStart=process.memoryUsage().rss;const q=call(w,{id:r.id,input:buf,fine:r.fine,qa:true});if(buf.byteLength!==0)throw Error('not detached');const v=await q,wall=performance.now()-start,ct=process.cpuUsage(cpu);
  const a=new Float64Array(v.moment),p=new Float64Array(v.spectra),b=new Float64Array(read(r.id+'-mom.bin')),ref=new Float64Array(read(r.id+'-points.bin'));if(a.length!==111||p.length!==ref.length)throw Error('output shape');let em=0,ep=0,maxRel=0;
  for(let j=0;j<a.length;j++){const e=Math.abs(a[j]-b[j]);em=Math.max(em,e);maxRel=Math.max(maxRel,e/Math.max(1e-30,Math.abs(b[j])));if(e>1e-8+1e-7*Math.abs(b[j]))throw Error('broadband tolerance '+r.id+' '+j+' '+e);checks++}
  for(let j=0;j<p.length;j++){const e=Math.abs(p[j]-ref[j]);ep=Math.max(ep,e);if(e>1e-7+1e-6*Math.abs(ref[j]))throw Error('spectral tolerance '+r.id+' '+j+' '+e);checks++}
  fs.writeFileSync(dir+'/'+r.id+'-js-mom.bin',Buffer.from(a.buffer));maxMoment=Math.max(maxMoment,em);maxPoint=Math.max(maxPoint,ep);maxWeighted=Math.max(maxWeighted,r.area*em);
  report.rows.push({id:r.id,r:r.r,T:r.T,nodes:r.nodes,fine:r.fine,nativeCPU:r.nativeCPU,nativeWall:r.nativeWall,workerMs:v.ms,wallMs:wall,cpuMs:(ct.user+ct.system)/1000,rssStart,rssEnd:process.memoryUsage().rss,scratchBytes:v.scratchBytes,momentMaxAbs:em,momentMaxRel:maxRel,pointMaxAbs:ep,weightedMaxError:r.area*em});
  console.log(r.id,r.r,r.nodes,v.ms,em,ep);
  fs.writeFileSync(new URL('direct-results.json',import.meta.url),JSON.stringify({...report,checks,maxMoment,maxPoint,maxWeighted},null,2)+'\n')
 }
 report.checks=checks;report.maxMoment=maxMoment;report.maxPoint=maxPoint;report.maxWeighted=maxWeighted;report.complete=report.rows.length===84;report.totalWorkerMs=report.rows.reduce((a,b)=>a+b.workerMs,0);report.totalCpuMs=report.rows.reduce((a,b)=>a+b.cpuMs,0);report.totalWallMs=report.rows.reduce((a,b)=>a+b.wallMs,0);report.totalNativeCPU=report.rows.reduce((a,b)=>a+b.nativeCPU,0);
 fs.writeFileSync(new URL('direct-results.json',import.meta.url),JSON.stringify(report,null,2)+'\n')
}finally{await w.terminate()}
