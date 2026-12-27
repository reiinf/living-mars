import {execFileSync,spawnSync} from 'node:child_process';
import fs from 'node:fs';import os from 'node:os';import path from 'node:path';import {pathToFileURL} from 'node:url';import assert from 'node:assert/strict';
import {COMMIT,defaultRepo,makeFixture} from './replay.mjs';import {constantLegacyFraction} from './oxygen.mjs';
const root=fs.mkdtempSync(path.join(os.tmpdir(),'oxygen-optin-')),repo=process.argv[2]??defaultRepo(), saved=new URL('./scale-only.patch',import.meta.url);
function edit(s,a,b){assert.equal(s.split(a).length,2);return s.replace(a,b);}
try{
 const original=path.join(root,'original'),challenger=path.join(root,'challenger');
 fs.mkdirSync(original);
 execFileSync('tar',['-xf','-','-C',original],{input:execFileSync('git',['-C',repo,'archive',COMMIT,'src','package.json','data/world.json'],{maxBuffer:10e6})});fs.cpSync(original,challenger,{recursive:true});
 const files={'src/airclimate.js':[
  ["import {openAtmosphere,stepAtmosphere}","import {ATMOSPHERE_PARAMETERS,openAtmosphere,stepAtmosphere}"],
  ['resolvedAirStep(s,c,weather,initial){','resolvedAirStep(s,c,weather,initial,globalDryReference=false){'],
  ['const dryness=1-mean(s.sites.map(x=>x.water));','// The opt-in reference uses an inherited scenario rate, not measured global weathering.\n const oxidationFraction=globalDryReference?ATMOSPHERE_PARAMETERS.defaultOxidationFraction:\n  .006+.009*(1-mean(s.sites.map(x=>x.water)));'],
  ['oxygenOxidationFraction:.006+.009*dryness','oxygenOxidationFraction:oxidationFraction']
 ],'src/world.js':[
  ["'nacl-genesis-v1':'climate-v7'}","'nacl-genesis-v1':'climate-v7','nacl-global-dry-reference-v1':'climate-v7'}"],
  ["w.historyRevision!=='nacl-genesis-v1'||w.chapters.length!==1","!['nacl-genesis-v1','nacl-global-dry-reference-v1'].includes(w.historyRevision)||w.chapters.length!==1"],
  ['resolvedAirStep(s,c,weather,w.geology)','resolvedAirStep(s,c,weather,w.geology,w.historyRevision===\'nacl-global-dry-reference-v1\')']
 ]};
 let patch='';for(const [file,edits] of Object.entries(files)){
  const a=path.join(original,file),b=path.join(challenger,file);let s=fs.readFileSync(a,'utf8');
  for(const [x,y] of edits)s=edit(s,x,y);fs.writeFileSync(b,s);
  const out=spawnSync('diff',['-u','--label','a/'+file,'--label','b/'+file,a,b],{encoding:'utf8'});assert.equal(out.status,1);
  patch+='diff --git a/'+file+' b/'+file+'\n'+out.stdout;
 }
 if(process.argv.includes('--write'))fs.writeFileSync(saved,patch);else assert.equal(fs.readFileSync(saved,'utf8'),patch);
 // The actual patch applies to an untouched tree and does not change data/world.json.
 execFileSync('git',['apply','--check',saved.pathname],{cwd:original});
 // Use the same non-storing iterator as the old-trajectory comparison only to read
 // exact tick results; public sample API stays intact. The optional selector resolves
 // once via world metadata, no edited O2 operator and no sentinel injection.
 for(const d of [original,challenger]){
  const p=path.join(d,'src/world.js'),s=fs.readFileSync(p,'utf8');
  fs.writeFileSync(p,edit(s,'return { epoch, sample(ms=Date.now()){','return { epoch, *ticks(days){let s=start;yield s;for(let i=0;i<days;i++){s=tick(s);yield s;}}, sample(ms=Date.now()){'));
 }
 const load=d=>import(pathToFileURL(path.join(d,'src/world.js')).href),{createWorld:canon}=await load(original),{createWorld:candidate}=await load(challenger);
 const spec=JSON.parse(fs.readFileSync(path.join(original,'data/world.json'))),newSpec={...spec,historyRevision:'nacl-global-dry-reference-v1'};
 assert.throws(()=>canon(newSpec));assert.throws(()=>candidate({...newSpec,chapters:[...newSpec.chapters,{...newSpec.chapters[0],id:'late',fromDay:10}]}));
 const fi=await makeFixture(repo);try{
 const N=36525,refs=[canon(spec),candidate(spec),candidate(newSpec),fi.world(constantLegacyFraction(.015))].map(w=>w.ticks(N));
 // Bit-for-bit for ALL model days, including every species, geology, sites and carry.
 for(let day=0;day<=N;day++){
  const states=refs.map(it=>it.next().value);assert.deepEqual(states[0],states[1]);assert.deepEqual(states[2],states[3]);
 }
 console.log('36526 frames: unmodified VII == patched VII; isolated reference == patched opt-in; all gas/geology/site ledgers match. Patch cleanly applies; no world.json/clock edits.');
 }finally{fi.close();}
}finally{fs.rmSync(root,{recursive:true,force:true});}

