/** Inactive candidate for future authorized Actions integration only. */
import fs from 'node:fs/promises';
import path from 'node:path';
import {createHash} from 'node:crypto';
import {execFileSync} from 'node:child_process';
import assert from 'node:assert/strict';
import {tracked} from '../../../.github/checkpoints/site.mjs';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {apiClient,actionsContext,buildCheckpointCandidate} from './proof.mjs';
const utf8=b=>new TextDecoder('utf-8',{fatal:true}).decode(b);
async function leaves(root,prefix=''){
 const arr=[];for(const e of await fs.readdir(root,{withFileTypes:true})){
  const rel=prefix+e.name,full=path.join(root,e.name);assert(!e.isSymbolicLink(),'site symlink: '+rel);
  if(e.isDirectory())arr.push(...await leaves(full,rel+'/'));
  else{assert(e.isFile()&&(await fs.lstat(full)).nlink===1,'nonregular site leaf');arr.push(rel)}
 }
 return arr;
}
export async function verifyExpandedInventory(root,site,proofDir,expectedProofSha){
 const expected=tracked(root);
 assert.match(expectedProofSha??'',/^[a-f0-9]{64}$/,'build-time proof pin required');
 const pb=await fs.readFile(path.join(proofDir,'proof.json'));assert.equal(sha(pb),expectedProofSha,'proof changed after verification');
 const proof=JSON.parse(utf8(pb)),ib=await fs.readFile(path.join(proofDir,'index.json')),m=JSON.parse(utf8(ib));
 assert.equal(sha(ib),proof.manifestSha256);assert.equal(proof.history.length,m.lastCompletedDay+1);
 assert(proof.history.every((s,i)=>s.day===i&&/^[a-f0-9]{64}$/.test(s.sha256)&&s.href==='shards/'+i+'-'+s.sha256+'.json'&&Number.isSafeInteger(s.bytes)&&s.bytes>0&&s.bytes<=65536));
 for(const s of m.shards)assert.deepEqual(s,proof.history[s.day]);
 const proofFiles=await leaves(proofDir);assert.equal(proofFiles.length,proof.history.length+2,'unexpected proof inventory');
 const allowedProof=new Set(['proof.json','index.json',...proof.history.map(s=>s.href)]);assert(proofFiles.every(f=>allowedProof.has(f)),'unexpected proof paths');
 const generated=new Map(proof.history.map(s=>['data/checkpoints/'+s.href,s]));generated.set('data/checkpoints/index.json',null);
 const files=await leaves(site);
 assert.equal(files.length,expected.size+generated.size,'unexpected expanded inventory count');
 for(const name of files){
  assert(expected.has(name)||generated.has(name),'unexpected site path: '+name);
  const bytes=await fs.readFile(path.join(site,name));
  if(expected.has(name)){
   const h=createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');
   assert.equal(h,expected.get(name),'published source differs from HEAD: '+name);
  }else if(generated.get(name)){
   const d=generated.get(name);assert.equal(bytes.length,d.bytes);assert.equal(sha(bytes),d.sha256);assert(bytes.equals(await fs.readFile(path.join(proofDir,d.href))),'proof shard differs from site');
  }else assert(bytes.equals(ib),'public index mismatch');
 }
 return files.length;
}
async function absent(p){try{await fs.lstat(p);throw Error('destination exists')}catch(e){if(e.code!=='ENOENT')throw e}}
export async function candidateSite(root,out,env=process.env){
 root=await fs.realpath(root);out=path.resolve(out);
 const parent=await fs.realpath(path.dirname(out));assert(parent!==root&&!parent.startsWith(root+path.sep),'separate staging directory required');
 await absent(out);
 const api=apiClient({token:env.GH_TOKEN});const ctx=await actionsContext(root,api,env);
 // Do not accept externally supplied UTC, repo, commit or proof path.
 const now=new Date().toISOString();
 const work=await fs.mkdtemp(path.join(parent,'.q287-site-'));
 try{
  const bundle=path.join(work,'bundle');
  const result=await buildCheckpointCandidate({root,out:bundle,ctx,api,asOf:now,exe:env.MARS_CHECKPOINT_CHROMIUM});
  const site=path.join(bundle,'site'),archive=path.join(work,'source.tar');await fs.mkdir(site);
  const paths=[...new Set([...tracked(root).keys()].map(p=>p.split('/')[0]))];
  execFileSync('git',['-C',root,'archive','--format=tar','--output='+archive,'HEAD','--',...paths,':(exclude)data/checkpoints']);
  execFileSync('tar',['-xf',archive,'-C',site,'--no-same-owner']);
  await fs.rename(path.join(bundle,'checkpoints'),path.join(site,'data/checkpoints'));
  const files=await verifyExpandedInventory(root,site,path.join(bundle,'proof'),result.proofSha);
  await absent(out);await fs.rename(bundle,out);
  return {...result,files};
 }finally{await fs.rm(work,{recursive:true,force:true})}
}
if(process.argv[1]&&path.resolve(process.argv[1])===path.resolve(new URL(import.meta.url).pathname)){
 if(process.argv[2]==='verify'){
  assert.equal(process.argv.length,6,'usage: candidate-site.mjs verify ROOT CANDIDATE_DIR PROOF_SHA');
  const root=await fs.realpath(process.argv[3]),dir=await fs.realpath(process.argv[4]);
  const files=await verifyExpandedInventory(root,path.join(dir,'site'),path.join(dir,'proof'),process.argv[5]);
  console.log(JSON.stringify({verified:true,files,proofSha:process.argv[5]}));
 }else{
  assert.equal(process.argv.length,4,'usage: candidate-site.mjs ROOT NEW_CANDIDATE_DIR');
  const r=await candidateSite(process.argv[2],process.argv[3]);console.log(JSON.stringify(r));
  if(process.env.GITHUB_OUTPUT)await fs.appendFile(process.env.GITHUB_OUTPUT,'generated='+r.generatedUtc+'\nworld='+r.world+'\nproof_sha='+r.proofSha+'\n');
 }
}
