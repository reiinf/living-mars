import fs from 'node:fs';
import path from 'node:path';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
import {build,stage,sha} from '../../scripts/produce-checkpoints.mjs';
import {reference,runtime,verifyIndex} from './policy.mjs';

const ROOTS=['.nojekyll','index.html','style.css','src','assets','data','docs','scripts','tests','README.md','CHANGELOG.md','GDD.md','package.json','CNAME','404.html','favicon.ico','robots.txt','sitemap.xml','LICENSE'];
const publicPath=p=>ROOTS.includes(p.split('/')[0]);
function check(v,m){if(!v)throw Error(m)}
const git=(root,...args)=>execFileSync('git',['-C',root,...args],{maxBuffer:24*1024*1024});
export function tracked(root){
 const out=new Map();
 for(const entry of git(root,'ls-tree','-r','-z','HEAD').toString('utf8').split('\0').filter(Boolean)){
  const sep=entry.indexOf('\t'),meta=entry.slice(0,sep),name=entry.slice(sep+1); if(!publicPath(name)||name.startsWith('data/checkpoints/'))continue;
  check(meta.match(/^100(644|755) blob [0-9a-f]{40}$/),'unsupported file in published tree: '+name);
  check(!/[\\\x00-\x1f]/.test(name)&&!name.split('/').some(s=>s.startsWith('.')&&s!=='.nojekyll'),'hidden/unsafe site pathname: '+name);
  out.set(name,meta.split(' ')[2]);
 }
 for(const file of ['index.html','style.css','data/world.json','data/observation-clock.json','.nojekyll'])check(out.has(file),'missing public entry '+file);
 return out;
}
function checkedFiles(dir,prefix=''){
 const arr=[];for(const ent of fs.readdirSync(dir,{withFileTypes:true})){
  const file=prefix+ent.name,full=path.join(dir,ent.name);check(!ent.isSymbolicLink(),'link in site: '+file);
  if(ent.isDirectory())arr.push(...checkedFiles(full,file+'/'));
  else{check(ent.isFile()&&fs.statSync(full).nlink===1,'nonregular/linked file in site: '+file);arr.push(file)}
 }return arr;
}
export function checkInventory(root,out,manifest){
 const expected=tracked(root);
 const generated=new Map(manifest.shards.map(s=>['data/checkpoints/'+s.href,s]));generated.set('data/checkpoints/index.json',null);
 const files=checkedFiles(out);check(files.length===expected.size+generated.size,'unexpected count in staged site');
 for(const name of files){
  check(expected.has(name)||generated.has(name),'unexpected path in site: '+name);
  const b=fs.readFileSync(path.join(out,name));
  if(expected.has(name)){
   // Compare *every* original leaf to its committed Git object, not a local working copy.
   const id=createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
   check(id===expected.get(name),'published bytes differ from HEAD: '+name);
  }else if(generated.get(name)){
   const s=generated.get(name);check(s.bytes===b.length&&s.sha256===sha(b),'generated payload changed');
  }else check(b.equals(Buffer.from(JSON.stringify(manifest)+'\n')),'index changed');
 }return files.length;
}
export async function buildSite(root,out,exe){
 root=fs.realpathSync(root);out=path.resolve(out);
 check(process.versions.node===runtime.node,'unexpected Node version');
 check(exe&&path.isAbsolute(exe)&&fs.existsSync(exe),'explicit Chrome binary required');
 check(execFileSync(exe,['--version'],{encoding:'utf8'}).trim()==='Google Chrome for Testing '+runtime.chrome,'unexpected Chrome version');
 check(createRequire(import.meta.url)('playwright/package.json').version===runtime.playwright,'unexpected Playwright');
 check(!fs.existsSync(out),'destination must not exist');
 const parent=fs.realpathSync(path.dirname(out));
 check(parent!==root&&!parent.startsWith(root+path.sep),'separate staging directory required');
 out=path.join(parent,path.basename(out));
 git(root,'diff','--exit-code','HEAD','--','src','data','scripts/produce-checkpoints.mjs'); // no dirty model/producer
 const working=fs.mkdtempSync(path.join(parent,'.mars-site-'));
 try{
  const fresh=path.join(working,'site'),cache=path.join(working,'states'),archive=path.join(working,'source.tar');fs.mkdirSync(fresh);
  const expected=tracked(root);
  const paths=[...new Set([...expected.keys()].map(p=>p.split('/')[0]))];
  git(root,'archive','--format=tar','--output='+archive,'HEAD','--',...paths,':(exclude)data/checkpoints');
  execFileSync('tar',['-xf',archive,'-C',fresh,'--no-same-owner']);
  // No caller-supplied UTC. Fixtures, cache restores and data from viewers cannot enter this build.
  const now=Date.now();const {x,source}=await reference(root,now);
  const {index,computed,steps}=await build({root,cache,asOf:new Date(now).toISOString(),browserExecutable:exe});
  verifyIndex(index,x,source,Date.now());
  check(Date.parse(index.generatedUtc)>=Date.parse(source.generatedUtc),'stale generation before release bootstrap');
  await stage({root,cache,out:path.join(fresh,'data/checkpoints'),browserExecutable:exe});
  const files=checkInventory(root,fresh,index);
  const report={generatedUtc:index.generatedUtc,world:index.worldSha256,lastCompletedDay:index.lastCompletedDay,files,shards:index.shards.length,computed,steps};
  fs.renameSync(fresh,out);return report;
 }finally{fs.rmSync(working,{recursive:true,force:true})}
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
 if(process.argv.length!==4)throw Error('usage: site.mjs ROOT FRESH-SITE-DIR (no clock override)');
 const report=await buildSite(process.argv[2],process.argv[3],process.env.MARS_CHECKPOINT_CHROMIUM);
 console.log(JSON.stringify(report));
 if(process.env.GITHUB_OUTPUT)fs.appendFileSync(process.env.GITHUB_OUTPUT,'generated='+report.generatedUtc+'\nworld='+report.world+'\n');
}
