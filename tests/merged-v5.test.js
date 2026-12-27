import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync as fs} from 'node:fs';
import {DAY,SITES,createWorld} from '../src/world.js';
import {HYDROLOGY_SITES} from '../src/hydrology.js';
import {ATMOSPHERE_SPECIES,openAtmosphere} from '../src/atmosphere.js';
// Freeze the originally published V5 experiment, including its obsolete gas-empty forecast.
const live=JSON.parse(fs(new URL('./pre-energy-world.json',import.meta.url)));
const prior=JSON.parse(fs(new URL('./pre-merged-v5-world.json',import.meta.url)));
const at=(w,t)=>w.sample(w.epoch+t*DAY);
const close=(a,b,tol=1e-8)=>assert(Math.abs(a-b)<=tol,`balance ${a} != ${b}`);
const sum=o=>Object.values(o).reduce((a,b)=>a+b,0);
test('combine only unelapsed compatible rules; preserve lived first day, remaining stock and boundary state',()=>{
 const {chapters,...initial}=live,{chapters:previous,...was}=prior;
 assert.deepEqual(initial,was);
 assert.deepEqual(chapters,[previous[0],{...previous.at(-1),fromDay:1}]);
 const w=createWorld(live),old=createWorld(prior);
 at(w,1000);for(let i=0;i<50;i++)assert.deepEqual(at(w,i/50),at(old,i/50));
 assert.deepEqual(at(w,1-1/DAY),at(old,1-1/DAY));
 const a=at(w,1),b=at(old,1);
 for(const k of ['day','age','temp','pressure','oxygenMbar','oxygenPct','geology','sites','stage','wet','living','notes'])assert.deepEqual(a[k],b[k],k);
 assert.equal(a.atmosphere.fromDay,1);assert.equal(a.hydrology.fromDay,1);
 assert.equal(a.daily.engine,'climate-v5');assert.equal(a.geochemistry.sites.length,3);
 assert.deepEqual(a.atmosphere.state,openAtmosphere(b.pressure,b.oxygenMbar,b.geology.gas));
 assert(b.geology.gas<initial.geology.gasMbarEq&&b.geology.heat<initial.geology.heatDegreeEq,'first day already spent part of impulse');
 for(let i=0;i<3;i++){const h=a.hydrology.sites[i],p=HYDROLOGY_SITES[SITES[i].id];assert.equal(h.ice,p.iceKgM2);assert.equal(h.liquid,0);assert.equal(h.vapor,0);assert.equal(h.readiness.ready,null);assert.equal(h.diagnostics.waterActivity,null);}
});
test('direct migration does not add heat or gas, and model remains sterile on a century horizon',()=>{
 const w=createWorld(live),opening=at(w,1),start=at(w,0),initial=opening.atmosphere.state;
 close(start.geology.gas-start.daily.volatiles,opening.geology.gas);
 close(start.geology.heat-start.daily.heat,opening.geology.heat);
 for(const d of [1,1.25,2,7,30,90,365,1000,36525]){
  const a=at(w,d),b=at(w,Math.floor(d)+1),state=a.atmosphere.state;
  if(d%1===0&&d<36525){
   close(a.daily.volatiles-a.daily.pressureLoss,b.pressure-a.pressure);close(a.daily.heat+a.daily.greenhouse+a.daily.cooling,b.temp-a.temp);
   close(a.daily.oxygenSource+a.daily.oxygenMixingDelta-a.daily.oxygenSink,b.oxygenMbar-a.oxygenMbar);
  }
  for(const k of Object.keys(ATMOSPHERE_SPECIES))close(['air','deep','bound','escaped'].reduce((n,r)=>n+state[r][k],0),['air','deep','bound','escaped'].reduce((n,r)=>n+initial[r][k],0));
  close(sum(state.deep),a.geology.gas);close(sum(state.air),a.pressure);assert(a.geology.gas<=opening.geology.gas&&a.geology.heat<=opening.geology.heat);
  for(let i=0;i<3;i++){const h=a.hydrology.sites[i];close(h.liquid+h.ice+h.vapor,HYDROLOGY_SITES[SITES[i].id].iceKgM2);assert.equal(h.readiness.ready,null);}
  assert.equal(a.daily.oxygenSource,0);assert.equal(a.living,0);assert(!a.notes.some(n=>/^(life-|city-|oxygen-bio)/.test(n.key)));
 }
 const last=at(w,36525);assert.equal(last.geology.gas,0);assert.equal(last.geology.heat,0);assert(last.pressure>0&&Number.isFinite(last.temp));
});
