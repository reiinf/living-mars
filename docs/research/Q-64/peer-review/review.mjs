import assert from 'node:assert/strict';import {readFile,writeFile,mkdtemp,rm} from 'node:fs/promises';import {tmpdir} from 'node:os';import {join} from 'node:path';import {spawnSync} from 'node:child_process';import {createHash} from 'node:crypto';import {Solver,unpack,compare} from '../model.mjs';
let n=0,worst={};const check=(x,k)=>{n++;assert.ok(x,k)};const eq=(a,b,t,k)=>{const e=Math.abs(a-b);worst[k]=Math.max(e,worst[k]||0);check(e<=t,`${k}: ${e} > ${t}`)};const reject=(f,k)=>{n++;assert.throws(f,k)};
let seed=64123;const u=(a,b)=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return a+(b-a)*seed/2**32};const arr=x=>Float64Array.from(x);const hash=b=>createHash('sha256').update(b).digest('hex');
function setup(Z,A,V,vertical=false,d=3,w=7,w2=w){return {rows:vertical?2:1,cols:vertical?1:2,dy:vertical?d:w,z:arr(Z),area:arr(A),initial:arr(V),dx:arr(vertical?[w,w2]:[d]),mask:new Uint8Array([1,0])}}
for(let i=0;i<250;i++){
 const vertical=i%2===0,Z=[u(-10,10),u(-10,10)],A=[10**u(-1,4),10**u(-1,4)],V=[u(0,5)*A[0],u(0,5)*A[1]],d=u(.5,100),w=u(.5,100),w2=u(.5,100),dt=10**u(-3,2);
 const x=setup(Z,A,V,vertical,d,w,w2),B=vertical?(w+w2)/2:w;
 const H=Z.map((z,j)=>z+V[j]/A[j]),s=H[0]>=H[1]?0:1,t=1-s,head=H[s]-H[t],over=H[s]-Math.max(...Z),inv=1/A[s]+1/A[t];
 let root=0,cap=Math.min(V[s],head/inv,over*A[s]);
 if(cap>0){let l=0,h=cap;for(let j=0;j<110;j++){const v=(l+h)/2,hh=Math.max(0,over-v/A[s]),dd=Math.max(0,head-v*inv);let f=0;if(hh&&dd){let aa=3*1.5e-6/hh,bb=3.71*hh*dd/d,cc=3.71*.0545**2/hh**(1/3);f=dt*B*hh*2*bb/(aa+Math.sqrt(aa**2+4*cc*bb));}if(v<f)l=v;else h=v;}root=(l+h)/2;}
 const r=new Solver(x).run({duration:dt,dt,record:1}),f=r.final;
 eq(V[s]-f[s],root,1e-8*Math.max(1,root),'scalar root');eq(f[0]+f[1],V[0]+V[1],1e-12*Math.max(1,V[0]+V[1]),'stock');
 check(f[0]>=0&&f[1]>=0,'nonnegative');
 eq(r.rows[1].outside_m3,f[1],1e-10,'mask volume');
 const q=new Solver(setup([...Z].reverse(),[...A].reverse(),[...V].reverse(),vertical,d,vertical?w2:w,vertical?w:w2)).run({duration:dt,dt,record:1});
 eq(q.final[1],f[0],1e-10*Math.max(1,V[0]+V[1]),'mirror');eq(q.final[0],f[1],1e-10*Math.max(1,V[0]+V[1]),'mirror');
}
const x=setup([0,0],[1,1],[1,0]);
const s=new Solver(x);x.initial[0]=100;x.area[0]=100;x.mask[0]=0;
 const r=s.run({duration:1,dt:1,record:1,onProgress:row=>{row.outside_m3=123;row.volume_residual_m3=NaN}});
check(r.final[0]+r.final[1]===1,'source arrays copied');eq(r.rows[1].outside_m3,r.final[1],1e-12,'callback copy');
for(const y of [setup([0,0],[1,1],[-1,0]),setup([NaN,0],[1,1],[1,0]),setup([0,0],[0,1],[1,0]),{...setup([0,0],[1,1],[1,0]),initial:arr([1])},{...setup([0,0],[1,1],[1,0]),z:new Float64Array(new SharedArrayBuffer(16))}])reject(()=>new Solver(y),'bad typed shape');
for(const y of [{dt:NaN},{duration:Infinity},{dt:0},{duration:1e9},{duration:1,dt:1e-9},{record:1001}])reject(()=>s.run(y),'bad resource');
for(const b of [new ArrayBuffer(23),new ArrayBuffer(24),new Uint8Array(24),new SharedArrayBuffer(24)])reject(()=>unpack(b),'bad header');
const fake=new ArrayBuffer(24);new Uint8Array(fake).set(Buffer.from('LMQ64V1\0'));let v=new DataView(fake);v.setUint32(8,2,true);v.setUint32(12,2,true);reject(()=>unpack(fake),'truncated fixture');v.setUint32(8,1e8,true);reject(()=>unpack(fake),'dimension limit');
for(const v of [arr([NaN,0]),arr([-1,0])])reject(()=>compare(r,v,arr([1,0]),new Uint8Array([1,0])),'comparison guard');
const rr=s.run({duration:0});rr.pruning.remaining_faces=-999;check(s.run({duration:0}).pruning.remaining_faces>=0,'pruning copy');
reject(()=>compare({...r,final:arr([1e308,1e308])},arr([0,0]),arr([0,0]),new Uint8Array([0,0])),'comparison accumulated overflow');
const base=new URL('../',import.meta.url),native=JSON.parse(await readFile(new URL('native-fixture.json',import.meta.url)));const nodes=JSON.parse(await readFile(new URL('../node-results.json',import.meta.url))),workers=JSON.parse(await readFile(new URL('../worker-results.json',import.meta.url)));
const temp=await mkdtemp(join(tmpdir(),'q64-peer-'));
try{
 const z=spawnSync('python',[new URL('../pack.py',import.meta.url).pathname,temp],{env:{...process.env,OPENBLAS_NUM_THREADS:'1',OMP_NUM_THREADS:'1',PYTHONDONTWRITEBYTECODE:'1'},encoding:'utf8'});check(z.status===0,'pack');
 for(const k of ['valles','hellas']){
  const b=await readFile(join(temp,k+'.bin'));let x=unpack(Uint8Array.from(b).buffer);let s=new Solver(x),r=s.run({duration:.9375,dt:.46875,record:2});
  const refsha=hash(new Uint8Array(x.reference.buffer,x.reference.byteOffset,x.reference.byteLength));check(refsha===native[k].final_archive_sha,'reference raw sha');
  check(hash(b)===nodes.sites[k].fixture_sha256&&hash(b)===workers.sites[k].fixture_sha256,'fixture sha');
  check(nodes.sites[k].final_sha256===refsha&&workers.sites[k].final_sha256===refsha,'both full archived replay SHA');
  check(hash(new Uint8Array(r.final.buffer))===native[k].two_step_sha,'actual two-step independent native equality');
  check(nodes.sites[k].unequal_cells===0&&workers.sites[k].unequal_cells===0,'full archive equality');
 }
} finally {await rm(temp,{recursive:true,force:true})}
check(workers.cancel_terminated&&workers.invalid_site_rejected&&workers.tampered_fixture_rejected,'actual worker controls');
const out={checks:n,worst,modelSha:hash(await readFile(new URL('../model.mjs',import.meta.url))),browserActuallyRun:false};await writeFile(new URL('review.json',import.meta.url),JSON.stringify(out,null,2)+'\n');console.log(out);
