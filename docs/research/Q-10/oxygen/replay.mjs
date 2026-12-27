// Isolate the frozen Git tree in an OS-managed temporary directory; install exactly
// one optional sink seam and a streaming read-only iterator over the EXACT daily tick.
// No operation writes into the supplied checkout. No network or npm dependencies.
import {execFileSync} from 'node:child_process';
import {mkdtempSync,readFileSync,writeFileSync,mkdirSync,rmSync,cpSync,existsSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join,resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
export const COMMIT='c501226ec24ef4325d27e4b5ef11c6314d1b44ea';
export const SHA={
 'src/world.js':'8ef0134c3a5f1d15279fa65268e86cd6a6e8fa5168f4e9019df42b532cf8d013',
 'src/airclimate.js':'c7de9976a9b686f2173551c7259f7e6a2d73e018c7640ca15d9d46136968f7b0',
 'src/atmosphere.js':'5ebd91c6c79080a54dfbd085d9fa399a0e8dbad00fad67f860fb2f785e99d315',
 'data/world.json':'fb088a9ba2aa981c5ca3d2aa80f9f9c66141cd9dcbfd46d36f87fe9e92c81361',
 'data/observation-clock.json':'07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f'
};
export const defaultRepo=()=>process.env.MARS_REPO??(existsSync(new URL('../../frozen-v7/src/world.js',import.meta.url))?new URL('../../frozen-v7/',import.meta.url).pathname:new URL('../mars-live-0918/',import.meta.url).pathname);
function edit(dir,name,pairs){
 const path=join(dir,name);let s=readFileSync(path,'utf8');
 for(const [a,b] of pairs){
   if(s.split(a).length!==2)throw Error('Stale or ambiguous fixture in '+name+': '+a);
   s=s.replace(a,b);
 }writeFileSync(path,s);
}
export async function makeFixture(repo=defaultRepo()){
 const root=mkdtempSync(join(tmpdir(),'mars-oxygen-'));
 try{
  const ref=join(root,'reference'),trial=join(root,'trial');mkdirSync(ref);
  if(createHash('sha256').update(readFileSync(join(repo,'src/world.js'))).digest('hex')===SHA['src/world.js']){
   cpSync(join(repo,'src'),join(ref,'src'),{recursive:true});cpSync(join(repo,'data'),join(ref,'data'),{recursive:true});writeFileSync(join(ref,'package.json'),'{"type":"module"}');
  }else{
   const tree=execFileSync('git',['-C',resolve(repo),'archive',COMMIT,'src','data/world.json','data/observation-clock.json','package.json'],{maxBuffer:10e6});
   execFileSync('tar',['-xf','-','-C',ref],{input:tree});
  }
  for(const [file,expected] of Object.entries(SHA))if(createHash('sha256').update(readFileSync(join(ref,file))).digest('hex')!==expected)throw Error('Pinned source changed: '+file);
  const spec=JSON.parse(readFileSync(join(ref,'data/world.json'),'utf8'));
  cpSync(ref,trial,{recursive:true});
  edit(trial,'src/world.js',[
    ['export function createWorld(spec){','export function createWorld(spec,oxygenTrial){'],
    ['resolvedAirStep(s,c,weather,w.geology)','resolvedAirStep(s,c,weather,w.geology,oxygenTrial)'],
    ['return { epoch, sample(ms=Date.now()){','return { epoch, *ticks(days){let s=start;yield s;for(let i=0;i<days;i++){s=tick(s);yield s;}}, sample(ms=Date.now()){']
  ]);
  edit(trial,'src/airclimate.js',[
    ['resolvedAirStep(s,c,weather,initial){','resolvedAirStep(s,c,weather,initial,oxygenTrial){'],
    ['initialGasMbarEq:initial.gasMbarEq,oxygenOxidationFraction','oxygenTrial,initialGasMbarEq:initial.gasMbarEq,oxygenOxidationFraction']
  ]);
  edit(trial,'src/atmosphere.js',[
    ['tempC,weather,volatiles,initialGasMbarEq,oxygenOxidationFraction=','oxygenTrial,tempC,weather,volatiles,initialGasMbarEq,oxygenOxidationFraction='],
    ['const oxygenUptake=Math.min(state.air.o2*oxygenOxidationFraction,Math.max(0,capacity-state.bound.o2),state.air.o2);',
     'const oxygenUptake=oxygenTrial?oxygenTrial({airO2MbarEq:state.air.o2,boundO2MbarEq:state.bound.o2,capMbarEq:capacity,pO2Pa:afterDegasO2*100,tempC}):Math.min(state.air.o2*oxygenOxidationFraction,Math.max(0,capacity-state.bound.o2),state.air.o2);if(!(oxygenUptake>=0&&oxygenUptake<=state.air.o2&&oxygenUptake<=Math.max(0,capacity-state.bound.o2)))throw Error("unbalanced candidate");']
  ]);
  const load=(d,p)=>import(pathToFileURL(join(d,'src',p)).href);
  const {createWorld}=await load(trial,'world.js'),{createWorld:untouched}=await load(ref,'world.js');
  const {HYDROLOGY_SITES}=await load(ref,'hydrology.js');
  return {spec,world:fn=>createWorld(spec,fn),untouched:()=>untouched(spec),hydro:HYDROLOGY_SITES,close:()=>rmSync(root,{recursive:true,force:true})};
 }catch(e){rmSync(root,{recursive:true,force:true});throw e;}
}
