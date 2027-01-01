/** Build a reversible local candidate of Q269, not a workflow activation.
 * Run after rollover, series, fragments, transport. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {execFileSync} from 'node:child_process';
const [root,transport,out,esbuild]=process.argv.slice(2).map(p=>path.resolve(p));
const old=path.join(root,'docs/research/Q-269/demo'),dst=path.join(out,'docs/research/Q-269/demo'),T=JSON.parse(fs.readFileSync(transport+'/transport-proof.json'));
const need=(x,m)=>{if(!x)throw Error(m)},sha=b=>createHash('sha256').update(b).digest('hex');
need(!fs.existsSync(out),'fresh staging root');need(T.base.rawBytes<=16_000_000&&T.groups.length>0&&T.groups.every((g,i)=>g.index===i&&g.bytes<=800000&&g.fragments.every(f=>f.rawBytes<=16_000_000)),'existing transport bounds');
fs.mkdirSync(path.dirname(dst),{recursive:true});fs.cpSync(old,dst,{recursive:true,filter:s=>!s.endsWith('.bin')&&!s.endsWith('/bundle-pin.mjs')});fs.symlinkSync(path.join(root,'assets'),path.join(out,'assets'),'dir');
const files=[...T.base.parts,...T.groups];for(const d of files){const b=fs.readFileSync(transport+'/'+d.file);need(b.length===d.bytes&&sha(b)===d.sha256,'transport payload');fs.writeFileSync(dst+'/'+d.file,b)}
const src=dst+'/src/', sub=(p,a,b)=>{const s=fs.readFileSync(p,'utf8');need(s.split(a).length===2,'unique patch '+p);fs.writeFileSync(p,s.replace(a,b))};
sub(src+'history-worker.mjs','slot=Math.max(0,Math.min(75,Math.floor((now-T.start)/T.slotMs))),group=Math.min(T.groups.length-1,Math.floor(Math.min(75,slot+1)/4))','lastSlot=T.groups.at(-1).lastSlot,slot=Math.max(0,Math.min(lastSlot,Math.floor((now-T.start)/T.slotMs))),group=T.groups.findIndex(g=>g.lastSlot>=Math.min(lastSlot,slot+1))');
sub(src+'bundle-reader.mjs','complete=b.stats.rows===1628','complete=b.frames.at(-1)[1]===meta.coverage.endUtcMs');
fs.writeFileSync(src+'transport-pin.mjs','export const TRANSPORT=Object.freeze('+JSON.stringify(T)+');\n');
for(const [entry,name] of [['app.js','app.bundle.js'],['history-worker.mjs','history-worker.bundle.js']]){execFileSync(esbuild,[src+entry,'--bundle','--format=esm','--target=es2022','--minify','--outfile='+src+name]);const p=dst+'/index.html',s=fs.readFileSync(p,'utf8');const re=new RegExp(name.replaceAll('.','\\.')+'\\?v=[a-f0-9]+','g');need(s.match(re)?.length===1,'cache bust '+name);fs.writeFileSync(p,s.replace(re,name+'?v='+sha(fs.readFileSync(src+name)).slice(0,12)))}
let checks=0,oldFails=0;
for(let now=T.start-3600000;now<=T.end+3600000;now+=60000){
 const last=T.groups.at(-1).lastSlot,s=Math.max(0,Math.min(last,Math.floor((now-T.start)/T.slotMs))),g=T.groups.findIndex(x=>x.lastSlot>=Math.min(last,s+1));
 need(g>=0&&T.groups[g].endUtcMs>=Math.min(T.end,Math.max(T.start,now)),'all elapsed history loaded');checks++;
 const old=Math.min(T.groups.length-1,Math.floor(Math.min(75,Math.max(0,Math.min(75,Math.floor((now-T.start)/T.slotMs)))+1)/4));if(T.groups[old].endUtcMs<Math.min(T.end,Math.max(T.start,now)))oldFails++;
}
console.log(JSON.stringify({checks,oldFails,baseRawBytes:T.base.rawBytes,bytes:T.totalBytes,rows:T.fullRows,groups:T.groups.length,appSHA:sha(fs.readFileSync(src+'app.bundle.js')),workerSHA:sha(fs.readFileSync(src+'history-worker.bundle.js'))},null,2))
