import test from 'node:test';
import assert from 'node:assert/strict';
import path from 'node:path';import os from 'node:os';import fs from 'node:fs';
import {fileURLToPath} from 'node:url';import {execFileSync} from 'node:child_process';import {createHash} from 'node:crypto';
import {refreshPlan,verifyIndex,reference,publicBase,runtime} from './policy.mjs';
import {tracked,checkInventory} from './site.mjs';
import {DAY} from '../../src/world.js';

const root=fs.realpathSync(fileURLToPath(new URL('../..',import.meta.url)));
const source=JSON.parse(fs.readFileSync(path.join(root,'data/checkpoints/index.json')));
const at=Date.parse(source.generatedUtc),{x}=await reference(root,at);
const anchor=source.shards.find(s=>s.day===(source.lastCompletedDay===36525?36525:Math.floor(source.lastCompletedDay/128)*128));
const payload=fs.readFileSync(path.join(root,'data/checkpoints',anchor.href));
const request=(manifest=source,opts={})=>async u=>{
 assert(u.startsWith(publicBase));
 if(u===publicBase+'index.json')return new Response(typeof manifest==='string'?manifest:JSON.stringify(manifest),{status:opts.indexStatus??200});
 assert.equal(u,publicBase+anchor.href);return new Response(opts.shard??payload,{status:opts.shardStatus??200});
};
test('real already-published stride needs no build or upload; a model day is not an event',async()=>{
 const p=await refreshPlan(root,{now:at,fetcher:request()});assert.equal(p.needed,false);assert.equal(p.boundary,anchor.day)
});
test('a newly completed stride or final 100-year ceiling asks for a real-clock rebuild',async()=>{
 if(source.lastCompletedDay===36525)return;
 const d=Math.min(36525,(Math.floor(source.lastCompletedDay/128)+1)*128);
 const p=await refreshPlan(root,{now:x.clock.firstUtc(x.epoch+d*DAY),fetcher:request()});assert.equal(p.needed,true);assert.equal(p.boundary,d);
 const terminal=await refreshPlan(root,{now:x.clock.firstUtc(x.epoch+36525*DAY),fetcher:request()});assert.equal(terminal.boundary,36525)
});
test('missing files, damaged payload or stale numeric signature request recovery, not a fictional observation', async()=>{
 const bad=structuredClone(source);bad.mathSha256='0'.repeat(64);
 for(const fn of [request('not JSON'),request('null'),request(bad),request(source,{indexStatus:404}),request(source,{shardStatus:410}),request(source,{shard:Buffer.from('bad')})])
  assert.equal((await refreshPlan(root,{now:at,fetcher:fn})).needed,true);
});
test('transient HTTP outage, oversized response and future UTC refuse blind replacement',async()=>{
 await assert.rejects(refreshPlan(root,{now:at,fetcher:request(source,{indexStatus:503})}),/HTTP failure/);
 await assert.rejects(refreshPlan(root,{now:at,fetcher:request('X'.repeat(131073))}),/size budget/);
 const m={...source,generatedUtc:new Date(at+1000).toISOString()};
 await assert.rejects(refreshPlan(root,{now:at,fetcher:request(m)}),/ahead of local UTC/);
});
test('publication refuses another runtime, foreign world/engine, changed genesis and future time',()=>{
 const bad=[
  {...source,producerRuntime:'Node '+process.version},
  {...source,mathSha256:'0'.repeat(64)},{...source,worldSha256:'0'.repeat(64)},{...source,engineSha256:'0'.repeat(64)},
  {...source,generatedUtc:new Date(at+1000).toISOString()},
  {...source,shards:source.shards.map((a,i)=>i===0?{...a,sha256:'f'.repeat(64),href:'shards/0-'+'f'.repeat(64)+'.json'}:a)}
 ];
 for(const item of bad)assert.throws(()=>verifyIndex(item,x,source,at));
 assert(runtime.archive.endsWith('/'+runtime.chrome+'/linux64/chrome-headless-shell-linux64.zip'));
});
function fixture(){
 const outer=fs.mkdtempSync(path.join(os.tmpdir(),'mars-pages-test-')),repo=path.join(outer,'repo'),site=path.join(outer,'site');
 fs.mkdirSync(repo);fs.mkdirSync(site);
 const files={'.nojekyll':'','index.html':'<p>Mars</p>','style.css':'','data/world.json':'{}','data/observation-clock.json':'{}','scripts/reader.mjs':'','tests/example.txt':'research'};
 for(const [name,bytes] of Object.entries(files))for(const r of [repo,site]){
  const p=path.join(r,name);fs.mkdirSync(path.dirname(p),{recursive:true});fs.writeFileSync(p,bytes);
 }
 const git=(...args)=>execFileSync('git',['-C',repo,...args],{stdio:'ignore'});git('init','-q');
 fs.mkdirSync(path.join(repo,'.github'));fs.writeFileSync(path.join(repo,'.github','runner.yml'),'not a site file');
 git('add','.');git('-c','user.name=Mars fixture','-c','user.email=fixture@localhost','commit','-qm','fictional local test');
 const m={shards:[]};fs.mkdirSync(path.join(site,'data/checkpoints'));fs.writeFileSync(path.join(site,'data/checkpoints/index.json'),JSON.stringify(m)+'\n');
 return {outer,repo,site,m,git};
}
test('only tracked ordinary public files and reachable generated leaves enter the artifact',()=>{
 const {outer,repo,site,m}=fixture();
 try{
  fs.writeFileSync(path.join(repo,'scratch.env'),'not a site file');
  const leaves=tracked(repo);assert(leaves.has('tests/example.txt')&&leaves.has('scripts/reader.mjs'));assert(!leaves.has('.github/runner.yml')&&!leaves.has('scratch.env'));
  assert.equal(checkInventory(repo,site,m),leaves.size+1);
  fs.writeFileSync(path.join(site,'index.html'),'x');assert.throws(()=>checkInventory(repo,site,m),/differ/);
  fs.writeFileSync(path.join(site,'index.html'),'<p>Mars</p>');fs.writeFileSync(path.join(site,'.env'),'no');assert.throws(()=>checkInventory(repo,site,m),/count/);
 }finally{fs.rmSync(outer,{recursive:true,force:true})}
});
test('tracked or staged links are rejected (never dereferenced in the upload)',()=>{
 const {outer,repo,site,m,git}=fixture();
 try{
  fs.symlinkSync('index.html',path.join(site,'oops'));assert.throws(()=>checkInventory(repo,site,m),/link/);
  fs.symlinkSync('../index.html',path.join(repo,'scripts','oops'));git('add','scripts/oops');git('-c','user.name=Mars fixture','-c','user.email=fixture@localhost','commit','-qm','invalid test');
  assert.throws(()=>tracked(repo),/unsupported file/);
 }finally{fs.rmSync(outer,{recursive:true,force:true})}
});
test('the exact deploy preflight shell blocks stale SHA, branch source, future/silent regressions, missing prior data, artifact age/coverage and runtime replacement',()=>{
 const workflow=fs.readFileSync(path.join(root,'.github/workflows/checkpoint-pages.yml'),'utf8');
 // Exercise the same shell used in the privileged job, with only GET responses substituted.
 const marker='      - name: Check Pages source, newest code, previous release and archive age\n';
 const steps=workflow.split(marker);assert.equal(steps.length,2,'unique deploy preflight step');
 const after=steps[1],parts=after.split('        run: |\n');assert.equal(parts.length,2,'unique deploy preflight shell');
 assert(parts[0].includes('PRIOR: ${{ needs.build.outputs.prior }}'));assert(parts[0].includes('END: ${{ needs.build.outputs.end }}'));
 const run=parts[1].split('      - name: Publish')[0].split('\n').map(l=>l.slice(10)).join('\n');
 assert(run.startsWith('set -euo pipefail'));
 const tmp=fs.mkdtempSync(path.join(os.tmpdir(),'mars-predeploy-fixture-'));
 try{
  fs.writeFileSync(path.join(tmp,'gh'),'#!/bin/sh\ncase "$2" in */pages) echo "$PAGE_SOURCE";; */main) echo "$REMOTE_SHA";; *) exit 1;; esac\n',{mode:0o700});
  // Separate endpoints and response bodies; mirror curl --fail only for the
  // sparse index, while active.json deliberately returns the HTTP status.
  fs.writeFileSync(path.join(tmp,'curl'),`#!/bin/sh
set -eu
out= url= fail=0 write=0
while [ "$#" -gt 0 ]; do
 case "$1" in
   -o) out=$2; shift;;
   -w) [ "$2" = '%{http_code}' ] || exit 90; write=1; shift;;
   --fail) fail=1;;
   https://reiinf.github.io/living-mars/*) url=$1;;
 esac
 shift
done
case "$url" in
 */data/checkpoints/index.json\?run=1)
  [ "$fail" = 1 ] && [ "$write" = 0 ] && [ "$out" = "$RUNNER_TEMP/previous-index.json" ] || exit 90
  [ "$INDEX_NETWORK" = OK ] || exit 28
  [ "$INDEX_STATUS" = 200 ] || exit 22
  cp "$RUNNER_TEMP/public.json" "$out";;
 */docs/research/Q-295/active.json\?run=1)
  [ "$fail" = 0 ] && [ "$write" = 1 ] && [ "$out" = "$RUNNER_TEMP/previous-active.json" ] || exit 90
  [ "$ACTIVE_NETWORK" = OK ] || exit 28
  cp "$RUNNER_TEMP/active.json" "$out"
  printf '%s' "$ACTIVE_STATUS";;
 *) exit 90;;
esac
`,{mode:0o700});
  const now=Date.now(),date=n=>new Date(now+n).toISOString(),state={schema:'living-mars-checkpoints-v1',worldSha256:source.worldSha256,generatedUtc:date(-120000),lastCompletedDay:2};
  const active=JSON.stringify({schema:'living-mars-active-release-v1',release:'ed-'+'a'.repeat(64),descriptorSha256:'a'.repeat(64),generatedUtc:date(-120000)}),digest=createHash('sha256').update(active).digest('hex');
  const go=(params={},prior=state,visible=active)=>{
   fs.writeFileSync(path.join(tmp,'public.json'),typeof prior==='string'?prior:JSON.stringify(prior));fs.writeFileSync(path.join(tmp,'active.json'),visible);
   return execFileSync('bash',['-c',run],{encoding:'utf8',stdio:'pipe',env:{...process.env,PATH:tmp+':'+process.env.PATH,RUNNER_TEMP:tmp,GITHUB_RUN_ID:'1',GITHUB_REPOSITORY:'reiinf/living-mars',GITHUB_SHA:'a'.repeat(40),REMOTE_SHA:'a'.repeat(40),PAGE_SOURCE:'workflow',INDEX_STATUS:'200',INDEX_NETWORK:'OK',ACTIVE_STATUS:'404',ACTIVE_NETWORK:'OK',BUILT_AT:date(-60000),WORLD:source.worldSha256,PRIOR:'absent',END:String(now+3600000),...params}})};
  // First cold cutover requires an actual 404; next release requires exact
  // same prior bytes, not just HTTP200 or a semantically similar pointer.
  assert.doesNotThrow(()=>go());
  assert.doesNotThrow(()=>go({PRIOR:digest,ACTIVE_STATUS:'200'}));
  for(const [label,params,prior,visible] of [
   ['legacy Pages source',{PAGE_SOURCE:'legacy'}],['newer main',{REMOTE_SHA:'b'.repeat(40)}],
   ['missing sparse index',{INDEX_STATUS:'404'}],['sparse outage',{INDEX_STATUS:'503'}],['sparse network fault',{INDEX_NETWORK:'timeout'}],
   ['stale build',{BUILT_AT:date(-7*60*60*1000)}],['future build',{BUILT_AT:date(60000)}],
   ['already expired coverage',{END:String(now-60000)}],['near expiry',{END:String(now+120000)}],
   ['newer public sparse',{}, {...state,generatedUtc:date(-30000)}],['future public sparse',{}, {...state,generatedUtc:date(60000)}],
   ['empty sparse',{},{}],['malformed sparse',{},'not JSON'],['foreign schema',{}, {...state,schema:'other'}],
   ['bad world digest',{}, {...state,worldSha256:'invalid'}],['negative day',{}, {...state,lastCompletedDay:-1}],['outside model ceiling',{}, {...state,lastCompletedDay:36526}],
   ['initial active already exists',{ACTIVE_STATUS:'200'}],['initial active redirect',{ACTIVE_STATUS:'302'}],['initial active server error',{ACTIVE_STATUS:'503'}],['initial active network fault',{ACTIVE_NETWORK:'timeout'}],
   ['retained active missing',{PRIOR:digest,ACTIVE_STATUS:'404'}],['retained active redirect',{PRIOR:digest,ACTIVE_STATUS:'302'}],['retained active server error',{PRIOR:digest,ACTIVE_STATUS:'503'}],['retained active network fault',{PRIOR:digest,ACTIVE_STATUS:'200',ACTIVE_NETWORK:'timeout'}],
   ['retained active digest differs',{PRIOR:digest,ACTIVE_STATUS:'200'},state,active+'\n'],['retained active pointer replaced',{PRIOR:digest,ACTIVE_STATUS:'200'},state,active.replace('ed-','new-')],['invalid prior digest',{PRIOR:'not-a-sha',ACTIVE_STATUS:'200'}]
  ])assert.throws(()=>go(params,prior,visible),undefined,label);
 }finally{fs.rmSync(tmp,{recursive:true,force:true})}
});
