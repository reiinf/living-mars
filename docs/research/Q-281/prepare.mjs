/** Build only an isolated candidate of the exact Q274/Q269 viewer. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {execFileSync} from 'node:child_process';
const [root,transport,out,esbuild]=process.argv.slice(2).map(p=>path.resolve(p)),old=path.join(root,'docs/research/Q-269/demo'),dst=path.join(out,'docs/research/Q-269/demo'),T=JSON.parse(fs.readFileSync(transport+'/transport-proof.json'));
const need=(x,m)=>{if(!x)throw Error(m)},sha=b=>createHash('sha256').update(b).digest('hex');
need(T.codec==='LMQ281A'&&!fs.existsSync(out),'fresh binary staging root');need(T.base.rawBytes<=16_000_000&&T.groups.length>0&&T.groups.every((g,i)=>g.index===i&&g.bytes<=800000&&g.fragments.every(f=>f.rawBytes<=16_000_000)),'transport bounds');
fs.mkdirSync(path.dirname(dst),{recursive:true});fs.cpSync(old,dst,{recursive:true,filter:s=>!s.endsWith('.bin')&&!s.endsWith('/bundle-pin.mjs')});fs.symlinkSync(path.join(root,'assets'),path.join(out,'assets'),'dir');
for(const d of [...T.base.parts,...T.groups]){const b=fs.readFileSync(transport+'/'+d.file);need(b.length===d.bytes&&sha(b)===d.sha256,'transport payload');fs.writeFileSync(dst+'/'+d.file,b)}
const src=dst+'/src/', sub=(p,a,b)=>{const s=fs.readFileSync(p,'utf8');need(s.split(a).length===2,'unique patch '+p+' '+a.slice(0,40));fs.writeFileSync(p,s.replace(a,b))};
fs.copyFileSync(new URL('./graph-codec.mjs',import.meta.url),src+'graph-codec.mjs');
sub(src+'history-worker.mjs',"import {TRANSPORT as T} from './transport-pin.mjs';","import {TRANSPORT as T} from './transport-pin.mjs';\nimport {decodeFragment} from './graph-codec.mjs';");
sub(src+'history-worker.mjs','x=JSON.parse(decoder.decode(raw))','x=decodeFragment(raw,shapes,p)');
sub(src+'history-worker.mjs','slot=Math.max(0,Math.min(75,Math.floor((now-T.start)/T.slotMs))),group=Math.min(T.groups.length-1,Math.floor(Math.min(75,slot+1)/4))','lastSlot=T.groups.at(-1).lastSlot,slot=Math.max(0,Math.min(lastSlot,Math.floor((now-T.start)/T.slotMs))),group=T.groups.findIndex(g=>g.lastSlot>=Math.min(lastSlot,slot+1))');
// The shared daily series is sorted, checked during the offline exact reconstruction.
// Use binary-search boundaries instead of scanning the entire model history at each selection.
sub(src+'history-worker.mjs','function expandWindows(w){','function dailySlice(rows,start,end){let lo=0,hi=rows.length;while(lo<hi){const m=(lo+hi)>>1;if(rows[m].ms<=start)lo=m+1;else hi=m}const first=lo;hi=rows.length;while(lo<hi){const m=(lo+hi)>>1;if(rows[m].ms<end)lo=m+1;else hi=m}return rows.slice(first,lo)}\nfunction expandWindows(w){');
sub(src+'history-worker.mjs','daily[i].filter(p=>p.ms>x.start&&p.ms<x.end)','dailySlice(daily[i],x.start,x.end)');
sub(src+'bundle-reader.mjs','complete=b.stats.rows===1628','complete=b.frames.at(-1)[1]===meta.coverage.endUtcMs');
fs.writeFileSync(src+'transport-pin.mjs','export const TRANSPORT=Object.freeze('+JSON.stringify(T)+');\n');
for(const [entry,name] of [['app.js','app.bundle.js'],['history-worker.mjs','history-worker.bundle.js']]){execFileSync(esbuild,[src+entry,'--bundle','--format=esm','--target=es2022','--minify','--outfile='+src+name]);const p=dst+'/index.html',s=fs.readFileSync(p,'utf8'),re=new RegExp(name.replaceAll('.','\\.')+'\\?v=[a-f0-9]+','g');need(s.match(re)?.length===1,'cache bust '+name);fs.writeFileSync(p,s.replace(re,name+'?v='+sha(fs.readFileSync(src+name)).slice(0,12)))}
let checks=0;for(let now=T.start-3600000;now<=T.end+3600000;now+=60000){
 const last=T.groups.at(-1).lastSlot,s=Math.max(0,Math.min(last,Math.floor((now-T.start)/T.slotMs))),g=T.groups.findIndex(x=>x.lastSlot>=Math.min(last,s+1));need(g>=0&&T.groups[g].endUtcMs>=Math.min(T.end,Math.max(T.start,now)),'all elapsed history loaded');checks++
}
console.log(JSON.stringify({checks,bytes:T.totalBytes,rows:T.fullRows,groups:T.groups.length,appSHA:sha(fs.readFileSync(src+'app.bundle.js')),workerSHA:sha(fs.readFileSync(src+'history-worker.bundle.js'))},null,2));
