/** Q210 producer (server only). Reconstruct and verify exact checkpoint from public Q21;
 * retained edition never publishes Q196 checkpoint payload. */
import fs from 'node:fs'; import path from 'node:path'; import {fileURLToPath,pathToFileURL} from 'node:url';
import {binding,build,stage,loadPrevious,MAX_CP} from '../Q-196/producer.mjs';
import {restorePublicCheckpoint,sha,ROOT} from '../Q-199/pipeline.mjs';
import {produce as rollups} from '../Q-204/produce.mjs';
import {previous as q21Previous} from '../../../scripts/produce-checkpoints.mjs';
const need=(v,m)=>{if(!v)throw Error(m)}, read=f=>JSON.parse(fs.readFileSync(f));
const exe=process.env.MARS_CHECKPOINT_CHROMIUM;
export async function reconstruct({from,cache,publicCheckpoint,root=ROOT,browserExecutable=exe}){
 need(!fs.existsSync(cache),'fresh producer cache');
 const tmp=cache+'.incoming';need(!fs.existsSync(tmp),'stale scratch cache');fs.mkdirSync(tmp,{recursive:true});
 try {
  const b=fs.readFileSync(path.join(from,'manifest.json'));need(b.length>0&&b.length<=768*1024,'manifest cap');
  const m=JSON.parse(b),x=await binding(root,browserExecutable);
  try{
   need(x.runtime&&m.identitySha256===x.identitySha256&&m.producerRuntime===x.producerRuntime,'prior numerical binding');
   const cps=[...q21Previous(publicCheckpoint,x).byDay.values()].map(v=>v.cp);await x.runtime.validate(cps);
   fs.mkdirSync(path.join(tmp,'chunks'));fs.mkdirSync(path.join(tmp,'checkpoints'));
   let total=0,n=0; const seen=new Set();
   for(const t of m.tiers)for(const d of t.chunks){
    need(/^chunks\/[a-f0-9]{64}\.json\.gz$/.test(d.href)&&d.href==='chunks/'+d.sha256+'.json.gz'&&!seen.has(d.href)&&Number.isSafeInteger(d.bytes)&&d.bytes>=1&&d.bytes<=768*1024,'chunk descriptor');
    seen.add(d.href);need(++n<=2500&&(total+=d.bytes)<=120_000_000,'archive bound');
    const data=fs.readFileSync(path.join(from,d.href));need(data.length===d.bytes&&sha(data)===d.sha256,'immutable chunk digest');fs.writeFileSync(path.join(tmp,d.href),data,{flag:'wx'});
   }
   need(m.checkpoints.length===1,'exact single tip descriptor');
   for(const d of m.checkpoints){
    need(Number.isSafeInteger(d.day)&&d.day>=0&&d.day<=36525&&Number.isSafeInteger(d.bytes)&&d.bytes>0&&d.bytes<=MAX_CP&&/^[a-f0-9]{64}$/.test(d.sha256)&&d.href==='checkpoints/'+d.day+'-'+d.sha256+'.json','checkpoint descriptor');
    const seed=cps.filter(c=>c.day<=d.day).sort((a,b)=>a.day-b.day).at(-1)??await x.runtime.genesis();
    await x.runtime.reset(seed);const cp=await x.runtime.checkpoint(d.day);await x.runtime.validate([cp]);
    const data=Buffer.from(JSON.stringify(cp)+'\n');need(data.length===d.bytes&&sha(data)===d.sha256,'reconstructed checkpoint must match exact immutable digest');
    fs.writeFileSync(path.join(tmp,d.href),data,{flag:'wx'});
   }
   fs.writeFileSync(path.join(tmp,'manifest.json'),b,{flag:'wx'});const p=loadPrevious(tmp,x);await x.runtime.validate(p.cps);
   fs.renameSync(tmp,cache);return {priorManifest:sha(b),day:p.cps.at(-1).day,checkpointSha256:m.checkpoints[0].sha256,records:p.byModel.size,bytes:total};
  }finally{await x.runtime?.close()}
 }finally{if(fs.existsSync(tmp))fs.rmSync(tmp,{recursive:true,force:true})}
}
export async function produce({work,asOf,source=null,publicCheckpoint=null,root=ROOT,browserExecutable=exe}){
 need(browserExecutable&&path.isAbsolute(browserExecutable),'explicit locked runtime');need(Date.parse(asOf)&&new Date(asOf).toISOString()===asOf,'canonical UTC');
 fs.mkdirSync(work,{recursive:true}); let publicProof=null;
 if(!publicCheckpoint){
  publicCheckpoint=path.join(work,'public-checkpoints');const x=await binding(root,browserExecutable);
  try{const r=await restorePublicCheckpoint({out:publicCheckpoint,x,asOf});publicProof=r.report;}finally{await x.runtime.close()}
 }
 const cache=path.join(work,'cache'),prior=source?await reconstruct({from:source,cache,publicCheckpoint,root,browserExecutable}):null;
 const out=path.join(work,'snapshots'),roll=path.join(work,'rollups');
 const r=await build({root,cache,asOf,browserExecutable,publishedCheckpointDir:publicCheckpoint});need(r.stats.publishedSeedStatus==='compatible','public seed required');
 await stage({root,cache,out,browserExecutable});const q=await rollups(out,roll,browserExecutable);const {oracle,...rollProof}=q;
 const result={asOf,publicProof,prior,stats:r.stats,manifestSha256:sha(fs.readFileSync(path.join(out,'manifest.json'))),identity:r.manifest.identitySha256,coverage:r.manifest.coverage,schedule:r.manifest.schedule,rollups:rollProof};
 fs.writeFileSync(path.join(work,'proof.json'),JSON.stringify(result,null,2)+'\n');return result;
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
 const [work,asOf,source,publicCheckpoint]=process.argv.slice(2);need(work&&asOf,'Usage produce.mjs WORK ISO_UTC [PRIOR_CLIENT_SNAPSHOTS|-] [PUBLIC_Q21_DIR]');
 console.log(JSON.stringify(await produce({work,asOf,source:source&&source!=='-'?source:null,publicCheckpoint}),null,2));
}
