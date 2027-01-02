/** Local actual committed site inventory + browser smoke, mocked no-prior run.
 * No external API or deployment. Current wall time only for the viewer test.
 */
import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {tracked} from '../../../.github/checkpoints/site.mjs';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {buildCheckpointCandidate} from './proof.mjs';
import {verifyExpandedInventory} from './candidate-site.mjs';
const P=path.dirname(new URL(import.meta.url).pathname),root=path.resolve(P,'../../..');
const temp=await fs.mkdtemp(path.join(path.dirname(root),'.q287-site-test-'));
const exe=process.env.MARS_CHECKPOINT_CHROMIUM;assert(exe&&path.isAbsolute(exe));
const now=new Date().toISOString(),headSha=execFileSync('git',['-C',root,'rev-parse','HEAD'],{encoding:'utf8'}).trim();
const ctx={runId:291001,workflowId:471245545,repoId:1511613573,headSha,event:'push',createdUtc:new Date(Date.parse(now)-60000).toISOString(),startedUtc:new Date(Date.parse(now)-30000).toISOString(),trust:{currentDigest:sha('fixture-only actual local site QA'),compatible:async()=>false}};
const api={json:async rel=>{assert(rel.includes('/actions/workflows/')&&rel.includes('/runs?'));return {total_count:0,workflow_runs:[]}},download:()=>{throw Error('no prior download permitted')}};
try{
 const bundle=path.join(temp,'bundle'),result=await buildCheckpointCandidate({root,out:bundle,ctx,api,asOf:now,exe});
 const site=path.join(bundle,'site'),archive=path.join(temp,'source.tar');await fs.mkdir(site);
 const paths=[...new Set([...tracked(root).keys()].map(p=>p.split('/')[0]))];
 execFileSync('git',['-C',root,'archive','--format=tar','--output='+archive,'HEAD','--',...paths,':(exclude)data/checkpoints']);execFileSync('tar',['-xf',archive,'-C',site,'--no-same-owner']);await fs.rm(archive);
 await fs.rename(path.join(bundle,'checkpoints'),path.join(site,'data/checkpoints'));
 const proofDir=path.join(bundle,'proof'),files=await verifyExpandedInventory(root,site,proofDir,result.proofSha);
 const raw=execFileSync(process.execPath,[path.join(P,'viewer-smoke.mjs'),site],{env:{...process.env,MARS_CHECKPOINT_CHROMIUM:exe},encoding:'utf8',timeout:120000,maxBuffer:2e6});
 const smoke=JSON.parse(raw.trim());assert(smoke.comparedSamples>=2&&smoke.fullGenesisReplay===false&&smoke.tip===result.lastCompletedDay);
 // Verify an extra historical day is exact and not just the current sparse refs.
 const proof=JSON.parse(await fs.readFile(path.join(proofDir,'proof.json'),'utf8'));
 const old=proof.history[1],f=path.join(site,'data/checkpoints',old.href),orig=await fs.readFile(f);
 assert.equal(sha(orig),old.sha256);await fs.appendFile(f,'x');
 await assert.rejects(()=>verifyExpandedInventory(root,site,proofDir,result.proofSha));await fs.writeFile(f,orig);
 const proofPath=path.join(proofDir,'proof.json'),proofBytes=await fs.readFile(proofPath);await fs.appendFile(proofPath,'x');
 await assert.rejects(()=>verifyExpandedInventory(root,site,proofDir,result.proofSha),/proof changed/);await fs.writeFile(proofPath,proofBytes);
 const unexpected=path.join(site,'data/checkpoints','unverified.bin');await fs.writeFile(unexpected,'bad');
 await assert.rejects(()=>verifyExpandedInventory(root,site,proofDir,result.proofSha),/unexpected expanded inventory count/);await fs.rm(unexpected);
 const receipt={status:'PASS',sourceHead:headSha,generatedUtc:result.generatedUtc,modelDay:result.lastCompletedDay,files,historyPaths:proof.history.length,manifestSha:result.manifestSha,smoke,negative:['tampered nonsparse historical route rejected','proof pin tamper rejected','extra route rejected'],scope:'Actual local committed root site; mock empty prior; no live deployment'};
 await fs.writeFile(path.join(P,'site-results.json'),JSON.stringify(receipt,null,2)+'\n');console.log(receipt);
}finally{await fs.rm(temp,{recursive:true,force:true})}
