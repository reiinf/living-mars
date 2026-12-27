// Verify the standalone pinned snapshots against the actually published VII implementation.
// Run from this folder or provide absolute versioned checkout root.
import {readFileSync as read,existsSync as exists} from 'node:fs';
import {dirname,resolve,join} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {FRAMES,PINS,MAX_WT,meltPoint,incidence} from './stand.mjs';
function search(){
 for(const start of [process.env.LIVING_MARS_ROOT,fileURLToPath(new URL('../../frozen-v7/',import.meta.url)),dirname(fileURLToPath(import.meta.url)),process.cwd()].filter(Boolean))
 for(let a=resolve(start);;a=dirname(a)){
  for(const p of [a,join(a,'mars-live-0916'),join(a,'living-mars')]){
   const w=join(p,'data/world.json');if(exists(w)&&createHash('sha256').update(read(w)).digest('hex')===PINS.world)return p;
  }
  if(a===dirname(a))break;
 }throw Error('Provide LIVING_MARS_ROOT pointing to pinned VII checkout');
}
const root=search(),at=x=>join(root,x),file=x=>read(at(x)),sha=b=>createHash('sha256').update(b).digest('hex');
assert.equal(sha(file('data/world.json')),PINS.world);assert.equal(sha(file('data/observation-clock.json')),PINS.clock);
const {createWorld,SITES,DAY}=await import(pathToFileURL(at('src/world.js'))),
 {createObservationClock}=await import(pathToFileURL(at('src/observation-clock.js'))),
 {solarAt,sunlight}=await import(pathToFileURL(at('src/solar.js'))),
 {HYDROLOGY_SITES}=await import(pathToFileURL(at('src/hydrology.js'))),
 nacl=await import(pathToFileURL(at('src/nacl-liquidus.js')));
const world=createWorld(JSON.parse(file('data/world.json'))),clock=createObservationClock(world.epoch,JSON.parse(file('data/observation-clock.json')));
const id=SITES.findIndex(s=>s.id==='hellas'),geo=SITES[id],hp=HYDROLOGY_SITES.hellas;
const near=(x,y,t=1e-10)=>assert.ok(Math.abs(x-y)<=t,`${x} ≠ ${y}`);
let count=0;
for(const f of Object.values(FRAMES)){
 const t=clock.modelAtUtc(Date.parse(f.utc)),s=world.sample(t),x=s.hydrology.sites[id],d=x.diagnostics;
 for(const [a,b] of [[s.age,f.age],[x.groundTempC,f.t],[x.liquid,f.liquid],[x.ice,f.ice],[x.vapor,f.vapor],[d.localPressureMbar,f.p],[d.vaporPartialMbar,f.pv],
 [d.exposedLiquidKgM2,f.exposed],[d.poreRetainedKgM2,f.pore],[d.coverage,f.coverage],[d.saltTotal,f.salt],[d.saltDissolved,f.dissolved],[d.waterActivity,f.aw],
 [hp.dryGasMolM2,f.dryMol],[hp.heatCapacityMJ*1e6,f.capacityJ],[hp.poreRetentionKgM2,f.poreCapacity]]){near(a,b);count++;}
 assert.equal(new Date(clock.firstUtc(world.epoch+f.age*DAY)).toISOString(),f.utc);count++;
 for(let h=0;h<48;h++){near(incidence(f.age,h*3600),sunlight(geo.lat,geo.lon,solarAt(world.epoch,t+h*3600000)));count++;}
}
near(MAX_WT,nacl.MAX_WT);count++;
for(let i=0;i<100;i++){near(meltPoint(i*.0005,.001),nacl.binaryMeltPoint(i*.0005,.001));count++;}
console.log('Pinned VII compatibility:',count,'checks; three source frames and binary liquidus exactly verified.');
