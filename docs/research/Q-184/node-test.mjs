import zlib from 'node:zlib';
import fs from 'node:fs';import path from 'node:path';import crypto from 'node:crypto';import {performance} from 'node:perf_hooks';
import {loadDerived,select,resultVector,finish,limits} from './selector.mjs';import {compare} from './check.mjs';
const m=JSON.parse(fs.readFileSync(new URL('manifest.json',import.meta.url)));const read=f=>{let b=fs.readFileSync(new URL(f.file,import.meta.url));if(b.length!==f.bytes||crypto.createHash('sha256').update(b).digest('hex')!==f.sha256)throw Error('fixture SHA '+f.file);if(f.gzip){b=zlib.gunzipSync(b);if(b.length!==f.rawBytes||crypto.createHash('sha256').update(b).digest('hex')!==f.rawSHA)throw Error('raw fixture SHA')}return b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength)};
const d=loadDerived(m,read(m.derived)),report={scope:'actual archived selection+partial moment aggregation only; no direct Mie cost included',node:process.version,limits,derivedBytes:m.derived.bytes,cases:[]},med=a=>[...a].sort((a,b)=>a-b)[Math.floor(a.length/2)];
for(const c of m.cases){
 const rows=new Float64Array(read(c.input));
 for(const r of c.refs){
  const ref=new Float64Array(read(r));let s=select(rows,c.columns,r.method,r.mode,d);const parity=compare(s,ref,c.rows,c.columns),times=[];const key=`${c.name}-${r.method}-${r.mode}`;
  if(process.env.Q184_OUT){fs.writeFileSync(path.join(process.env.Q184_OUT,key+'-mom.bin'),Buffer.from(s.mom.buffer));fs.writeFileSync(path.join(process.env.Q184_OUT,key+'-result.bin'),Buffer.from(resultVector(s).buffer))}
  for(let i=0;i<5;i++){
   const cpu=process.cpuUsage(),start=performance.now(),rss0=process.memoryUsage().rss;let peak=rss0;
   for(let j=0;j<10;j++){s=select(rows,c.columns,r.method,r.mode,d);peak=Math.max(peak,process.memoryUsage().rss)}
   const ms=performance.now()-start,t=process.cpuUsage(cpu);times.push({cpuMs:(t.user+t.system)/1000/10,wallMs:ms/10,rssStart:rss0,rssPeak:peak})
  }
  report.cases.push({key,parity,times,median:{cpuMs:med(times.map(x=>x.cpuMs)),wallMs:med(times.map(x=>x.wallMs)),rssPeak:med(times.map(x=>x.rssPeak))},inputBytes:rows.byteLength,decisionBytes:s.decision.byteLength,aggregateBytes:s.agg.byteLength,workingMomentsBytes:s.mom.byteLength,fallbackBytes:s.fallback.byteLength,complete:s.complete});
 }
}
const c=m.cases[0],rows=new Float64Array(read(c.input)),d0=select(rows,c.columns,'q178','finite',d);let guards=0;
function fails(fn){try{fn()}catch(e){guards++;return}throw Error('unexpected pass')}
for(const [i,v]of [[0,-1],[1,NaN],[2,250.1],[2,.79],[3,-1],[3,0],[4,2],[5,6],[6,0]]){const x=rows.slice();x[i]=v;if(i===6&&rows[6]===0)continue;fails(()=>select(x,c.columns,'q178','finite',d))}
fails(()=>select(rows,c.columns,'q178','unknown',d));fails(()=>finish(d0,d0.fallback.slice(1),new Float64Array((d0.fallback.length-1)*111)));const fake=d0.fallback.slice();fake[0]+=1;fails(()=>finish(d0,fake,new Float64Array(fake.length*111)));fails(()=>finish(d0,d0.fallback,new Float64Array(d0.fallback.length*111)));
report.guardChecks=guards;fs.writeFileSync(new URL('node-results.json',import.meta.url),JSON.stringify(report,null,2)+'\n');console.log(JSON.stringify(report.cases.map(x=>({key:x.key,median:x.median,missing:x.parity.missing,maxAgg:x.parity.maxAgg})),null,2));
