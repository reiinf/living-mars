// Frozen source reader; only a transient copy gets an optional transfer operator.
// No checkout or public files change. Run from repo or stand folder.
import fs from 'node:fs';import os from 'node:os';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import assert from 'node:assert/strict';
const here=path.dirname(fileURLToPath(import.meta.url)),hash=b=>createHash('sha256').update(b).digest('hex');
export const expectedWorldHash='8b0f7ed92293e302c4043274cfc7cd7d2d667757f5d4dbbe24f16b58eb96214b';
export function findFrozen(root=process.env.MARS_ROOT){
 const dirs=root?[root,path.join(root,'docs/research/frozen-v8')]:[path.join(here,'../../frozen-v8'),path.join(here,'../mars-q11-release/docs/research/frozen-v8')];
 for(const p of dirs)if(fs.existsSync(path.join(p,'sha256.json')))return p;
 throw Error('MARS_ROOT must point to the immutable frozen-v8 input (or its containing checkout).');
}
export async function makeFixture(root){
 const source=findFrozen(root);
 const manifest=fs.readFileSync(path.join(source,'sha256.json'));
 assert.equal(hash(manifest),'c76520985d57c2bec37b769657d638a5a9f37e77bbff296404d1ca0bcff61ed0');
 const hashes=JSON.parse(manifest);
 for(const [rel,want] of Object.entries(hashes))assert.equal(hash(fs.readFileSync(path.join(source,rel))),want,rel);
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'mars-q11-degas-'));
 try{
 const ref=path.join(dir,'reference'),trial=path.join(dir,'trial');
 fs.cpSync(source,ref,{recursive:true});fs.cpSync(source,trial,{recursive:true});
 function edit(name,pairs){const file=path.join(trial,'src',name);let s=fs.readFileSync(file,'utf8');
 for(const [a,b] of pairs){assert.equal(s.split(a).length,2,'stale source seam in '+name);s=s.replace(a,b);}fs.writeFileSync(file,s);}
 edit('world.js',[
   ['export function createWorld(spec){','export function createWorld(spec,degasTrial){'],
   ['resolvedAirStep(s,c,weather,w.geology)','resolvedAirStep(s,c,weather,w.geology,degasTrial)'],
   ['return { epoch, sample(ms=Date.now()){','return { epoch, *ticks(days){let s=start;yield s;for(let i=0;i<days;i++){s=tick(s);yield s;}}, sample(ms=Date.now()){']
 ]);
 edit('airclimate.js',[
  ['resolvedAirStep(s,c,weather,initial){','resolvedAirStep(s,c,weather,initial,degasTrial){'],
  ['initialGasMbarEq:initial.gasMbarEq,oxygenOxidationFraction','degasTrial,initialGasMbarEq:initial.gasMbarEq,oxygenOxidationFraction']
 ]);
 edit('atmosphere.js',[
  ['tempC,weather,volatiles,initialGasMbarEq,oxygenOxidationFraction=','degasTrial,tempC,weather,volatiles,initialGasMbarEq,oxygenOxidationFraction='],
  ['const requested=Math.max(0,(198-oldPressure)*.007*volatiles*weather)*gasActivity;',
   'const requested=degasTrial?degasTrial({oldPressure,deepTotal,initialGasMbarEq,weather,volatiles}):Math.max(0,(198-oldPressure)*.007*volatiles*weather)*gasActivity;if(!finite(requested))throw Error("Nonfinite transfer");']
 ]);
 const load=(d,name)=>import(pathToFileURL(path.join(d,'src',name)).href);
 const {createWorld}=await load(trial,'world.js'),{createWorld:untouched}=await load(ref,'world.js');
 const spec=JSON.parse(fs.readFileSync(path.join(ref,'data/world.json')));
 function localSpec({heat=1,volatiles=1}={}){return {...spec,chapters:[{...spec.chapters[0],heat,volatiles}]};}
 return {spec,world:({trial,heat=1,volatiles=1}={})=>createWorld(localSpec({heat,volatiles}),trial),
  reference:()=>untouched(spec),close:()=>fs.rmSync(dir,{recursive:true,force:true})};
 }catch(e){fs.rmSync(dir,{recursive:true,force:true});throw e;}
}

