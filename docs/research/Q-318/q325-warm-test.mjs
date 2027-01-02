/** Local deterministic acceptance of the incremental entry; no real token/Actions writes. */
import fs from 'node:fs/promises';import path from 'node:path';import assert from 'node:assert/strict';import {execFileSync} from 'node:child_process';
import {checkpointProduction} from './q325-warm-producer.mjs';
import {REPO,WORKFLOW,SCHEMA} from '../Q-287/proof.mjs';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {binding,loadPrevious} from '../Q-196/producer.mjs';
import {produce} from '../Q-204/produce.mjs';
const root=path.resolve(new URL('../../..',import.meta.url).pathname),out=path.resolve(process.argv[2]),exe=process.env.MARS_CHECKPOINT_CHROMIUM;
assert(exe&&out);await fs.mkdir(out);const source=execFileSync('git',['-C',root,'rev-parse','HEAD'],{encoding:'utf8'}).trim();
const A=new Date(Math.floor(Date.now()/60000)*60000).toISOString(),B=new Date(Date.parse(A)+86400000).toISOString(),iso=t=>new Date(t).toISOString();
const trust={currentDigest:sha('fixture-only not production'),compatible:async s=>s===source},repoId=111,workflowId=222;
function ctx(runId,t){return {runId,repoId,workflowId,trust,headSha:source,event:'workflow_dispatch',startedUtc:iso(Date.parse(t)-120000),createdUtc:iso(Date.parse(t)-180000)}}
function run(c,t){const repo={id:repoId,full_name:REPO};return {id:c.runId,workflow_id:workflowId,path:WORKFLOW,head_branch:'main',head_sha:source,repository:repo,head_repository:repo,event:c.event,run_attempt:1,status:'completed',conclusion:'success',created_at:c.createdUtc,run_started_at:c.startedUtc,updated_at:iso(Date.parse(t)+120000)}}
function api(r=null,a=null,zip=null){return {async json(rel){
 if(rel.includes('/workflows/')&&rel.includes('/runs?'))return {workflow_runs:r?[r]:[]};
 if(rel.includes('/runs/')&&rel.includes('/artifacts?'))return {total_count:a?1:0,artifacts:a?[a]:[]};
 if(rel.endsWith('/runs/'+r?.id))return r;
 if(rel.endsWith('/artifacts/'+a?.id))return a;
 throw Error('unexpected fixture API '+rel)
 },async download(){return zip}}}
async function archive(p){const z=p+'.zip';execFileSync('python3',['-c',`import sys,pathlib,zipfile
p=pathlib.Path(sys.argv[1])
with zipfile.ZipFile(sys.argv[2],'w',compression=zipfile.ZIP_DEFLATED) as z:
 for x in sorted(p.rglob('*')):
  if x.is_file():z.write(x,x.relative_to(p).as_posix())`,p,z]);return fs.readFile(z)}
const checkPublic=async(root,raw,proof)=>{const bytes=await fs.readFile(path.join(root,'data/checkpoints/index.json'));const m=JSON.parse(bytes);for(const d of m.shards){assert.deepEqual(d,proof.history[d.day]);assert((await fs.readFile(path.join(root,'data/checkpoints',d.href))).equals(await fs.readFile(path.join(raw,d.href))))}return sha(bytes)};
const work=async(n,t,c,ap,mode)=>{const start=performance.now();const d=path.join(out,n);const r=await checkpointProduction({root,out:d,ctx:c,api:ap,asOf:t,exe,mode,checkPublic});console.log(n,r.raw,r.presentation,Math.round(performance.now()-start));return {d,r,ms:performance.now()-start}};
const a=await work('A',A,ctx(1001,A),api(),'seed'),ra=run(ctx(1001,A),A),zip=await archive(path.join(a.d,'raw'));
const art={id:9001,name:SCHEMA+'-'+ra.id,expired:false,size_in_bytes:zip.length,digest:'sha256:'+sha(zip),created_at:iso(Date.parse(A)+30000),expires_at:iso(Date.parse(A)+3*86400000),workflow_run:{id:ra.id,repository_id:repoId,head_repository_id:repoId,head_branch:'main',head_sha:source}};
const negatives=[];
for(const [name,ap,c] of [['no prior',api(),ctx(2001,B)],['expired',api(ra,{...art,expired:true},zip),ctx(2002,B)],['changed recipe',api(ra,art,zip),{...ctx(2003,B),trust:{...trust,compatible:async()=>false}}],['tampered archive',api(ra,art,Buffer.concat([zip,Buffer.from('x')])),ctx(2004,B)]]){
 const d=path.join(out,'negative-'+negatives.length);await assert.rejects(()=>checkpointProduction({root,out:d,ctx:c,api:ap,asOf:B,exe,mode:'warm',checkPublic}));assert.deepEqual(await fs.readdir(d),[]);negatives.push(name)
}
const b=await work('B',B,ctx(1002,B),api(ra,art,zip),'warm'),cold=await work('cold-B',B,ctx(1003,B),api(),'seed');
assert.equal(b.r.raw.steps,b.r.raw.day-a.r.raw.day);assert.equal(b.r.raw.independentSteps,b.r.raw.steps);assert(b.r.presentation.reused>0&&b.r.presentation.seedDay>=a.r.raw.day);
const read=async p=>JSON.parse(await fs.readFile(p));
const pa=await read(path.join(a.d,'raw/proof.json')),pb=await read(path.join(b.d,'raw/proof.json')),pc=await read(path.join(cold.d,'raw/proof.json'));
assert.deepEqual(pb.history,pc.history);assert.deepEqual(pa.history,pb.history.slice(0,pa.history.length));
for(const d of pb.history){const actual=await fs.readFile(path.join(b.d,'raw',d.href));assert(actual.equals(await fs.readFile(path.join(cold.d,'raw',d.href))));if(d.day<=pa.lastCompletedDay)assert(actual.equals(await fs.readFile(path.join(a.d,'raw',d.href))))}
const q=await binding(root,exe);let rows;try{const vb=loadPrevious(path.join(b.d,'presentation'),q),vc=loadPrevious(path.join(cold.d,'presentation'),q);assert.deepEqual(vb.m,vc.m);assert.deepEqual([...vb.byModel],[...vc.byModel]);rows=vb.byModel.size}finally{await q.runtime.close()}
console.log('raw + all presentation exact',rows);
const first=await produce(path.join(cold.d,'presentation'),path.join(out,'roll-cold'),exe),second=await produce(path.join(b.d,'presentation'),path.join(out,'roll-warm'),exe,path.join(b.d,'raw'));
assert.equal(first.manifestSha256,second.manifestSha256);assert.deepEqual(first.oracle,second.oracle);assert.equal(first.checks,second.checks);
const m=await read(path.join(out,'roll-cold/manifest.json'));for(const d of m.chunks)assert((await fs.readFile(path.join(out,'roll-cold',d.href))).equals(await fs.readFile(path.join(out,'roll-warm',d.href))));
const r={status:'PASS',scope:'local mock Actions; no hosted proof',source,A,B,oldRaw:pa.history.length,allRaw:pb.history.length,rows,newRawSteps:b.r.raw.steps,independent:b.r.raw.independentSteps,oldRows:b.r.presentation.reused,newRows:b.r.presentation.sampled,zipBytes:zip.length,negative:negatives,roll:{chunks:m.chunks.length,checks:first.checks,coldMs:first.elapsedMs,warmMs:second.elapsedMs,anchorStats:second.anchorStats},ms:{seed:a.ms,warm:b.ms,cold:cold.ms}};
await fs.writeFile(path.join(out,'result.json'),JSON.stringify(r,null,2)+'\n');console.log(JSON.stringify(r,null,2))
