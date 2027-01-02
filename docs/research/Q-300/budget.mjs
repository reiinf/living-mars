import {execFileSync} from 'node:child_process';
import {readFileSync,readdirSync,lstatSync} from 'node:fs';
import {extname,join,resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {tracked} from '../../../.github/checkpoints/site.mjs';
const LIMIT=1_000_000_000, CAP=900_000_000, WARN=720_000_000;
export const bands={warn:WARN,cap:CAP,platform:LIMIT};
function integer(x){if(!Number.isSafeInteger(x)||x<0)throw Error('invalid size');return x;}
export function assess(bytes){integer(bytes);return {bytes,band:bytes>LIMIT?'platform-limit':bytes>CAP?'stop':bytes>=WARN?'review':'ok',headroom:{warn:WARN-bytes,cap:CAP-bytes,platform:LIMIT-bytes}};}
function add(obj,key,n){obj[key]=(obj[key]??0)+n;}
export function committed(root){
 const paths=tracked(root);const sizes=new Map();const byRoot={},byExtension={};let bytes=0,npz=0;
 for(const row of execFileSync('git',['-C',root,'ls-tree','-r','-l','-z','HEAD'],{maxBuffer:32*1024*1024}).toString().split('\0').filter(Boolean)){
  const i=row.indexOf('\t'),p=row.slice(i+1);if(!paths.has(p))continue;
  const [,type,sha,raw]=row.slice(0,i).trim().split(/\s+/);if(type!=='blob'||sha!==paths.get(p)||sizes.has(p))throw Error('tree mismatch');
  const n=integer(Number(raw));sizes.set(p,n);bytes+=n;add(byRoot,p.split('/')[0],n);add(byExtension,extname(p)||'[none]',n);if(p.startsWith('docs/research/')&&p.endsWith('.npz'))npz+=n;
 }
 if(sizes.size!==paths.size)throw Error('incomplete tree');
 return {head:execFileSync('git',['-C',root,'rev-parse','HEAD'],{encoding:'utf8'}).trim(),files:sizes.size,bytes,byRoot,byExtension,scienceNpzBytes:npz};
}
export function stageSize(root){
 let files=0,bytes=0;
 function walk(dir){for(const x of readdirSync(dir)){const p=join(dir,x),s=lstatSync(p);if(s.isSymbolicLink())throw Error('link in stage');if(s.isDirectory())walk(p);else{if(!s.isFile()||s.nlink!==1)throw Error('invalid file in stage');files++;bytes+=integer(s.size);}}}
 walk(root);return {files,...assess(bytes)};
}
export function manifestSize(path){
 const b=readFileSync(path),m=JSON.parse(b);if(m.schema!=='living-mars-checkpoints-v1'||!Array.isArray(m.shards)||!m.shards.length)throw Error('invalid index');
 const seen=new Set();let bytes=b.length;
 for(const s of m.shards){if(typeof s.href!=='string'||seen.has(s.href)||!(/^[a-zA-Z0-9._/-]+$/.test(s.href))||s.href.split('/').includes('..'))throw Error('invalid shard path');seen.add(s.href);bytes+=integer(s.bytes);}
 return {files:m.shards.length+1,bytes,generatedUtc:m.generatedUtc,lastCompletedDay:m.lastCompletedDay,world:m.worldSha256};
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url){
 const [mode,first,second]=process.argv.slice(2);let out;
 if(mode==='committed'&&first){const source=committed(first),checkpoint=second?manifestSize(second):null;out={source,checkpoint,assessed:assess(source.bytes+(checkpoint?.bytes??0)),note:checkpoint?'Estimate only: tracked bytes + manifest-declared payload; not verified public inventory.':'Committed source lower bound; generated checkpoints excluded.'};}
 else if(mode==='stage'&&first&&!second){out=stageSize(first);}
 else throw Error('usage: budget.mjs committed ROOT [checkpoint-index] | stage ACTUAL-STAGED-DIR');
 console.log(JSON.stringify(out,null,2));if((out.assessed??out).band==='stop'||(out.assessed??out).band==='platform-limit')process.exitCode=2;
}
