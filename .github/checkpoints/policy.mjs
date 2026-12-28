import fs from 'node:fs';
import path from 'node:path';
import {pathToFileURL} from 'node:url';
import {identity,sha} from '../../scripts/produce-checkpoints.mjs';
import {validateManifest} from '../../src/checkpoint-cache.js';
import {DAY} from '../../src/world.js';
import {CHECKPOINT_STRIDE as STRIDE,CHECKPOINT_CAP as CAP} from '../../src/checkpoint-schema.js';

export const runtime=JSON.parse(fs.readFileSync(new URL('./runtime.json',import.meta.url)));
export const publicBase='https://reiinf.github.io/living-mars/data/checkpoints/';
function check(v,m){if(!v)throw Error(m)}
export function verifyIndex(m,x,source,now){
  validateManifest(m,x.clock,now,{world:x.binding.worldSha256,clock:x.binding.clockSha256});
  check(m.engineSha256===x.binding.engineSha256 && JSON.stringify(m.engineFiles)===JSON.stringify(x.binding.engineFiles),'engine changed');
  check(m.mathSha256===source.mathSha256 && m.producerRuntime==='Chromium '+runtime.chrome,'unreviewed browser signature');
  check(m.shards[0].sha256===source.shards[0].sha256,'genesis checkpoint changed');
}
export async function reference(root,now){
  const x=await identity(root);
  const source=JSON.parse(fs.readFileSync(path.join(root,'data/checkpoints/index.json')));
  verifyIndex(source,x,source,now);
  return {x,source};
}
async function bytes(url,limit,fetcher){
  // Never follow a redirect with plan data or tokens; only public tracked evidence is consulted.
  const r=await fetcher(url,{redirect:'error',cache:'no-store',signal:AbortSignal.timeout(15000)});
  if(r.status===404||r.status===410)return null; // a missing published artifact needs rebuilding
  check(r.ok,'temporary HTTP failure '+r.status); // do not deploy blind after a service outage
  check(Number(r.headers.get('content-length')||0)<=limit,'response exceeds size budget');
  const chunks=[];let n=0;
  for await(const c of r.body){n+=c.length;check(n<=limit,'response exceeds size budget');chunks.push(c)}
  return Buffer.concat(chunks,n);
}
export async function refreshPlan(root,{now=Date.now(),fetcher=globalThis.fetch}={}){
  const {x,source}=await reference(root,now);
  const d=Math.floor((x.clock.modelAtUtc(now)-x.epoch)/DAY);
  const boundary=d===CAP?CAP:Math.floor(d/STRIDE)*STRIDE;
  const body=await bytes(publicBase+'index.json',128*1024,fetcher);
  if(!body)return {needed:true,reason:'published index missing',boundary};
  let m;
  try{m=JSON.parse(body)}catch{return {needed:true,reason:'published index unreadable',boundary}}
  if(!m||typeof m!=='object'||Array.isArray(m))return {needed:true,reason:'published index unreadable',boundary};
  // A rollback of the wall clock or a concurrent newer index must not schedule an old deployment.
  check(!(Date.parse(m.generatedUtc)>now),'published index is ahead of local UTC; no deployment');
  try{verifyIndex(m,x,source,now)}catch{return {needed:true,reason:'published index incompatible',boundary}}
  const anchor=m.shards.find(s=>s.day===boundary);
  if(!anchor)return {needed:true,reason:'new completed 128-day boundary',boundary};
  const b=await bytes(publicBase+anchor.href,64*1024,fetcher);
  if(!b||b.length!==anchor.bytes||sha(b)!==anchor.sha256)return {needed:true,reason:'current anchor missing or damaged',boundary};
  return {needed:false,reason:'current 128-day anchor already available',boundary};
}
if(process.argv[1] && pathToFileURL(process.argv[1]).href===import.meta.url){
  if(process.argv.length!==3)throw Error('usage: policy.mjs ROOT');
  const p=await refreshPlan(path.resolve(process.argv[2]));console.log(JSON.stringify(p));
  if(process.env.GITHUB_OUTPUT)fs.appendFileSync(process.env.GITHUB_OUTPUT,'needed='+p.needed+'\n');
}
