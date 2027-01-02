/** Independent static re-read after staging both immutable editions.
 * Does not claim browser authentication of arbitrary hostile same-origin JS. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {execFileSync} from 'node:child_process';
const [source,site,oldDir,newDir,out]=process.argv.slice(2).map(p=>path.resolve(p)),root=path.join(site,'docs/research/Q-295'),sha=b=>createHash('sha256').update(b).digest('hex'),need=(x,m)=>{if(!x)throw Error(m)};
let checks=0;function ck(x,m){need(x,m);checks++}
function list(dir,prefix=''){let arr=[];for(const ent of fs.readdirSync(dir,{withFileTypes:true}).sort((a,b)=>a.name.localeCompare(b.name))){const f=dir+'/'+ent.name,rel=prefix+ent.name;ck(!ent.isSymbolicLink(),'stage symlink');if(ent.isDirectory())arr.push(...list(f,rel+'/'));else{const b=fs.readFileSync(f);arr.push({path:rel,bytes:b.length,sha256:sha(b)})}}return arr}
const css=fs.readFileSync(source+'/docs/research/Q-286/demo/style.css'),cssSHA=sha(css),files=list(root),poolExpected=new Map(),editions=[];
for(const dir of [oldDir,newDir]){const p=JSON.parse(fs.readFileSync(dir+'/pointer.json')),T=JSON.parse(fs.readFileSync(dir+'/transport.json')),ed=root+'/'+p.release,r=fs.readFileSync(ed+'/release.json'),d=JSON.parse(r);
 ck(sha(r)===p.descriptorSha256&&p.release==='ed-'+sha(r)&&d.identity===p.identity&&d.cssSha256===cssSHA,'descriptor binding');
 const actual=list(ed).filter(x=>x.path!=='release.json');ck(JSON.stringify(actual)===JSON.stringify(d.files),'every edition file checksum + inventory');
 ck(fs.readFileSync(ed+'/style.css').equals(css),'Q293 CSS exact bytes');
 ck(d.transportSha256===sha(JSON.stringify(T))&&d.projectedRowsSha256===T.projectedRowsSha256,'exact edition transport');
 const html=fs.readFileSync(ed+'/index.html','utf8');for(const n of ['app.bundle.js','history-worker.bundle.js'])ck(html.includes(n+'?v='+sha(fs.readFileSync(ed+'/src/'+n)).slice(0,12)),'bundle cache key');
 for(const q of [T.boot,...T.shards,...T.groups]){const b=fs.readFileSync(root+'/pool/'+q.file);ck(b.length===q.bytes&&sha(b)===q.sha256,'pool file');if(poolExpected.has(q.file))ck(poolExpected.get(q.file).sha256===q.sha256,'shared pin');poolExpected.set(q.file,q)}
 editions.push({release:p.release,files:actual.length+1,bytes:actual.reduce((n,f)=>n+f.bytes,r.length),cssSha256:cssSHA})
}
ck(fs.readdirSync(root+'/pool').length===poolExpected.size,'no orphan pool file');
const head=execFileSync('git',['-C',source,'rev-parse','HEAD'],{encoding:'utf8'}).trim();ck(head==='3b27c3789f3ac2dff7d3596a6856e7c00f30c2fb','exact source HEAD');
execFileSync('git',['-C',source,'diff','--exit-code','HEAD','--','docs/research/Q-286','src','data','index.html','style.css','.github'],{stdio:'ignore'});checks++;
const result={status:'PASS',sourceHead:head,checks,files:files.length,bytes:files.reduce((n,f)=>n+f.bytes,0),poolFiles:poolExpected.size,poolBytes:[...poolExpected.values()].reduce((n,f)=>n+f.bytes,0),cssSha256:cssSHA,editions,inventory:files};
fs.writeFileSync(out,JSON.stringify(result,null,2));console.log(JSON.stringify({...result,inventory:files.length},null,2));
