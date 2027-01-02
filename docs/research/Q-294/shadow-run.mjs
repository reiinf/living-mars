/** Branch-only build job; never deploy or upload site. */
import fs from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {tracked} from '../../../.github/checkpoints/site.mjs';
import {actionsContext,apiClient,artifactName,buildCheckpointCandidate} from './shadow-proof.mjs';
import {assertOperation,branchBoundary,validateShadowContext} from './shadow-policy.mjs';
const P=path.dirname(fileURLToPath(import.meta.url));
const runtimeRoots=['.nojekyll','index.html','style.css','src','assets','data'];
const utf8=b=>new TextDecoder('utf-8',{fatal:true}).decode(b);
async function absent(p){try{await fs.lstat(p);throw Error('destination exists')}catch(e){if(e.code!=='ENOENT')throw e}}
async function leaves(root,prefix=''){
 const arr=[];for(const e of await fs.readdir(root,{withFileTypes:true})){
  const rel=prefix+e.name,full=path.join(root,e.name);assert(!e.isSymbolicLink(),'shadow runtime symlink');
  if(e.isDirectory())arr.push(...await leaves(full,rel+'/'));
  else{assert(e.isFile()&&(await fs.lstat(full)).nlink===1,'shadow runtime nonregular leaf');arr.push(rel)}
 }return arr;
}
export async function verifyShadowRuntime(root,site,proofDir,expectedProofSha){
 const expected=new Map([...tracked(root)].filter(([p])=>runtimeRoots.includes(p.split('/')[0])));
 const pb=await fs.readFile(path.join(proofDir,'proof.json')),ib=await fs.readFile(path.join(proofDir,'index.json'));
 assert.match(expectedProofSha??'',/^[a-f0-9]{64}$/);assert.equal(sha(pb),expectedProofSha,'shadow proof seal changed');
 const p=JSON.parse(utf8(pb)),m=JSON.parse(utf8(ib));assert.equal(sha(ib),p.manifestSha256);
 assert.equal(p.history.length,m.lastCompletedDay+1);assert(p.history.length<=2001,'shadow daily path budget');
 assert(p.history.every((s,i)=>s.day===i&&/^[a-f0-9]{64}$/.test(s.sha256)&&s.href==='shards/'+i+'-'+s.sha256+'.json'&&Number.isSafeInteger(s.bytes)&&s.bytes>0&&s.bytes<=65536));
 for(const s of m.shards)assert.deepEqual(s,p.history[s.day]);
 const proofPaths=new Set(['proof.json','index.json',...p.history.map(s=>s.href)]),actualProof=await leaves(proofDir);
 assert.equal(actualProof.length,proofPaths.size);assert(actualProof.every(f=>proofPaths.has(f)),'unexpected shadow proof path');
 const generated=new Map(p.history.map(s=>['data/checkpoints/'+s.href,s]));generated.set('data/checkpoints/index.json',null);
 const files=await leaves(site);assert.equal(files.length,expected.size+generated.size,'unexpected runtime inventory');
 let bytes=0;
 for(const f of files){
  assert(expected.has(f)||generated.has(f),'unexpected runtime leaf '+f);
  const b=await fs.readFile(path.join(site,f));bytes+=b.length;
  if(expected.has(f))assert.equal(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex'),expected.get(f),'shadow UI differs from committed source '+f);
  else if(generated.get(f)){
   const d=generated.get(f);assert.equal(b.length,d.bytes);assert.equal(sha(b),d.sha256);assert(b.equals(await fs.readFile(path.join(proofDir,d.href))),'shadow proof vs site mismatch')
  }else assert(b.equals(ib),'shadow index mismatch');
 }
 assert(bytes<=64*1024*1024,'shadow runtime byte budget');return {files:files.length,bytes,inventorySha:sha(Buffer.from(JSON.stringify(files.sort())))};
}
export async function localRuntime({root,bundle,exe,result}){
 const proofDir=path.join(bundle,'proof'),site=path.join(bundle,'runtime'),archive=path.join(bundle,'runtime.tar');
 await fs.mkdir(site);
 // Only committed runtime roots, not all research artifacts. Nothing here is published.
 execFileSync('git',['-C',root,'archive','--format=tar','--output='+archive,'HEAD','--',...runtimeRoots,':(exclude)data/checkpoints']);
 assert((await fs.stat(archive)).size<=64*1024*1024,'shadow runtime tar budget');
 execFileSync('tar',['-xf',archive,'-C',site,'--no-same-owner']);await fs.rm(archive);
 await fs.rename(path.join(bundle,'checkpoints'),path.join(site,'data/checkpoints'));
 const pre=await verifyShadowRuntime(root,site,proofDir,result.proofSha);
 const raw=execFileSync(process.execPath,[path.join(P,'../Q-287/viewer-smoke.mjs'),site],{env:{...process.env,MARS_CHECKPOINT_CHROMIUM:exe},encoding:'utf8',timeout:120000,maxBuffer:2e6});
 const smoke=JSON.parse(raw.trim());assert(smoke.comparedSamples>=2&&smoke.fullGenesisReplay===false&&smoke.tip===result.lastCompletedDay,'shadow viewer smoke');
 const seal=await verifyShadowRuntime(root,site,proofDir,result.proofSha);assert.deepEqual(seal,pre);
 await fs.rm(site,{recursive:true,force:true}); // no site artifact, even in output bundle
 return {inventory:seal,smoke};
}
// Conservative pre-upload bound for pinned ZIP action: no large proof may
// leave the runner. Actual authenticated ZIP size is additionally checked <=4MiB.
export function assertUploadBudget(result){
 const raw=result.historyBytes+result.proofBytes,files=result.archivePaths+2;
 assert(Number.isSafeInteger(raw)&&raw>0&&Number.isSafeInteger(files)&&files>2&&files<=2003,'shadow proof upload inventory');
 const conservativeZipBytes=raw+Math.ceil(raw*.02)+1024*files+4096;
 assert(conservativeZipBytes<=4*1024*1024,'shadow pre-upload budget exceeded; no upload');
 return {rawProofBytes:raw,files,conservativeZipBytes,maxZipBytes:4*1024*1024,retentionDays:3};
}
export async function buildShadow({root,out,ctx,api,asOf,exe,checkBoundary=branchBoundary,verifyRuntime=localRuntime}){
 validateShadowContext(ctx);assert(ctx.operation!=='skip','skip must not build');
 root=await fs.realpath(root);out=path.resolve(out);const parent=await fs.realpath(path.dirname(out));assert(parent!==root&&!parent.startsWith(root+path.sep));
 await absent(out);const work=await fs.mkdtemp(path.join(parent,'.q294-run-'));
 try{
  const bundle=path.join(work,'bundle');
  const r=assertOperation(await buildCheckpointCandidate({root,out:bundle,ctx,api,asOf,exe}),ctx);
  const uploadBudget=assertUploadBudget(r);
  const local=await verifyRuntime({root,bundle,exe,result:r});
  const after=await checkBoundary({root,api,ctx});
  const receipt={status:'verified-shadow-only',operation:ctx.operation,series:ctx.series,sequence:ctx.sequence,compatEpoch:ctx.compatEpoch,artifactName:artifactName(ctx.runId,ctx),result:r,uploadBudget,local,boundaryBefore:ctx.boundary??null,boundaryAfter:after};
  await fs.writeFile(path.join(bundle,'receipt.json'),JSON.stringify(receipt,null,2)+'\n',{flag:'wx'});
  await absent(out);await fs.rename(bundle,out);
  return receipt;
 }finally{await fs.rm(work,{recursive:true,force:true})}
}
async function outputs(fields){
 if(process.env.GITHUB_OUTPUT){
  assert(Object.values(fields).every(s=>!/[\r\n]/.test(String(s))),'unsafe workflow output');
  await fs.appendFile(process.env.GITHUB_OUTPUT,Object.entries(fields).map(([k,v])=>k+'='+v+'\n').join(''));
 }
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
 const [op,root,out]=process.argv.slice(2);
 assert((op==='plan'&&process.argv.length===4)||(op==='build'&&process.argv.length===5),'usage: shadow-run.mjs plan ROOT | build ROOT NEW_BUNDLE');
 const api=apiClient({token:process.env.GH_TOKEN}),ctx=await actionsContext(root,api);
 if(op==='plan'){
  const info={operation:ctx.operation,run_build:String(ctx.operation!=='skip'),main_before:ctx.boundary.mainHead,artifact_name:artifactName(ctx.runId,ctx),series:ctx.series};
  console.log(JSON.stringify({...info,boundary:ctx.boundary}));await outputs(info);
 }else{
  const result=await buildShadow({root,out,ctx,api,asOf:new Date().toISOString(),exe:process.env.MARS_CHECKPOINT_CHROMIUM});
  console.log(JSON.stringify(result));
  await outputs({proof_sha:result.result.proofSha,manifest_sha:result.result.manifestSha,history_count:result.result.archivePaths,artifact_name:result.artifactName,main_before:result.boundaryBefore.mainHead,generated:result.result.generatedUtc});
 }
}
