/** Dedicated CURRENT-run artifact round trip. This path may attest the current
 * upload but NEVER makes it eligible for prior resume; findPrior still requires
 * a distinct completed-success run. No artifact/API/Pages writes.
 */
import fs from 'node:fs/promises';
import path from 'node:path';
import os from 'node:os';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {execFileSync} from 'node:child_process';
import assert from 'node:assert/strict';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {actionsContext,apiClient,artifactName,inspectProof} from './shadow-proof.mjs';
import {branchBoundary,checkCurrentRun,REPO,validateShadowContext} from './shadow-policy.mjs';
const P=path.dirname(fileURLToPath(import.meta.url)),route='/repos/'+REPO;
const must=(v,m)=>{if(!v)throw Error(m)};
const id=x=>Number.isSafeInteger(x)&&x>0;
const hex=/^[0-9a-f]{64}$/;
function time(x){must(typeof x==='string'&&/^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d(?:\.\d{3})?Z$/.test(x),'UTC timestamp');const n=Date.parse(x);must(Number.isSafeInteger(n)&&new Date(n).toISOString()===(x.includes('.')?x:x.slice(0,-1)+'.000Z'),'canonical timestamp');return n}
export function normalizedDigest(v){must(typeof v==='string'&&/^(?:sha256:)?[a-f0-9]{64}$/.test(v),'artifact digest output');return v.startsWith('sha256:')?v:'sha256:'+v}
export function validateCurrentArtifact(a,r,ctx,expectedId,digest,now){
 checkCurrentRun(r,ctx);
 must(a&&a.id===expectedId&&a.name===artifactName(ctx.runId,ctx)&&a.expired===false,'current artifact identity');
 must(Number.isSafeInteger(a.size_in_bytes)&&a.size_in_bytes>0&&a.size_in_bytes<=4*1024*1024,'shadow ZIP budget');must(a.digest===digest,'upload action digest does not match authenticated metadata');
 const b=a.workflow_run;must(b&&b.id===ctx.runId&&b.repository_id===ctx.repoId&&b.head_repository_id===ctx.repoId&&b.head_branch===ctx.branch&&b.head_sha===ctx.headSha,'artifact belongs to another run');
 must(time(a.created_at)>=time(r.run_started_at)&&time(a.created_at)<=now&&time(a.expires_at)>now&&time(a.expires_at)-time(a.created_at)<=3*86400000+1000,'artifact creation/expiry/retention');
}
// Only propagation absence is retried, never digest/ownership mismatches or API failures.
export async function downloadCurrent({api,ctx,artifactId,digest,now=()=>Date.now(),sleep=n=>new Promise(r=>setTimeout(r,n))}){
 validateShadowContext(ctx);must(id(artifactId),'invalid artifact ID');digest=normalizedDigest(digest);
 for(let attempt=0;attempt<4;attempt++){
  const r=await api.json(route+'/actions/runs/'+ctx.runId);checkCurrentRun(r,ctx);
  const list=await api.json(route+'/actions/runs/'+ctx.runId+'/artifacts?name='+artifactName(ctx.runId,ctx)+'&per_page=100',{missing:true});
  if(list){
   must(Number.isSafeInteger(list.total_count)&&Array.isArray(list.artifacts)&&list.total_count===list.artifacts.length&&list.artifacts.length<=100,'incomplete artifact list');
   const matches=list.artifacts.filter(a=>a.name===artifactName(ctx.runId,ctx));must(matches.length<=1,'duplicate current artifact');
   if(matches.length){
    const a=matches[0];validateCurrentArtifact(a,r,ctx,artifactId,digest,now());
    const detail=await api.json(route+'/actions/artifacts/'+artifactId,{missing:true});
    if(detail){
     validateCurrentArtifact(detail,r,ctx,artifactId,digest,now());
     must(['id','digest','size_in_bytes','created_at','expires_at'].every(k=>detail[k]===a[k]),'artifact metadata changed');
     const zip=await api.download(detail);
     if(zip!==null){
      must(Buffer.isBuffer(zip)&&zip.length===detail.size_in_bytes&&'sha256:'+sha(zip)===digest,'downloaded bytes differ from independent upload pin');
      return {r,a:detail,zip,attempts:attempt+1}
     }
    }
   }
  }
  if(attempt<3)await sleep(1000*2**attempt);
 }
 throw Error('current verified artifact did not become available within bounded retries');
}
export async function roundtrip({root,api,ctx,expected,now=()=>Date.now(),sleep,checkBoundary=branchBoundary}){
 validateShadowContext(ctx);must(!['skip','cancel-probe'].includes(ctx.operation),'skip/cancel may not be attested');
 must(hex.test(expected.proofSha??'')&&hex.test(expected.manifestSha??'')&&Number.isInteger(expected.historyPaths)&&expected.historyPaths>0&&expected.historyPaths<=2001&&/^[a-f0-9]{40}$/.test(expected.mainBefore??''),'bad build outputs');
 const {r,a,zip,attempts}=await downloadCurrent({api,ctx,artifactId:expected.artifactId,digest:expected.digest,now,sleep});
 const work=await fs.mkdtemp(path.join(os.tmpdir(),'q294-roundtrip-'));
 try{
  const z=path.join(work,'artifact.zip'),dir=path.join(work,'proof');
  await fs.writeFile(z,zip,{flag:'wx'});
  execFileSync('python3',[path.join(P,'shadow-archive.py'),z,dir],{maxBuffer:1024*1024,stdio:['ignore','pipe','pipe']});
  const bytes=await fs.readFile(path.join(dir,'proof.json'));must(sha(bytes)===expected.proofSha,'round-trip proof differs from sealed build');
  const proof=await inspectProof({root,dir,r,a,ctx,now:now()});
  must(proof.status==='warm'&&proof.manifestSha===expected.manifestSha&&proof.history.length===expected.historyPaths,'round-trip semantic proof mismatch');
  const boundary=await checkBoundary({root,api,ctx});
  return {status:'PASS',scope:'current shadow round-trip ONLY, not prior eligibility',runId:ctx.runId,artifactId:a.id,artifactDigest:a.digest,proofSha:expected.proofSha,manifestSha:proof.manifestSha,historyPaths:proof.history.length,zipBytes:zip.length,attempts,mode:proof.proof.mode,series:ctx.series,compatEpoch:ctx.compatEpoch,mainBefore:expected.mainBefore,mainAfter:boundary.mainHead,mainRefUnchanged:expected.mainBefore===boundary.mainHead,boundary};
 }finally{await fs.rm(work,{recursive:true,force:true})}
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
 assert.equal(process.argv.length,3,'usage: shadow-verify.mjs ROOT');
 const root=process.argv[2],api=apiClient({token:process.env.GH_TOKEN}),ctx=await actionsContext(root,api);
 const result=await roundtrip({root,api,ctx,expected:{artifactId:Number(process.env.EXPECTED_ARTIFACT_ID),digest:process.env.EXPECTED_ARTIFACT_DIGEST,proofSha:process.env.EXPECTED_PROOF_SHA,manifestSha:process.env.EXPECTED_MANIFEST_SHA,historyPaths:Number(process.env.EXPECTED_HISTORY_COUNT),mainBefore:process.env.EXPECTED_MAIN_BEFORE}});
 console.log(JSON.stringify(result));
}
