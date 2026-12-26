import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {DAY,createWorld,SITES} from '../src/world.js';
import {volcanicAtmosphere,volcanicLocalStep,ESCAPE_FRACTION} from '../src/geology.js';
const source=JSON.parse(fs.readFileSync(new URL('./pre-atmosphere-world.json',import.meta.url)));
const v3Spec=JSON.parse(fs.readFileSync(new URL('./pre-hydrology-world.json',import.meta.url)));
const previous=JSON.parse(fs.readFileSync(new URL('./pre-reservoir-world.json',import.meta.url)));
const at=(w,day)=>w.sample(w.epoch+day*DAY);
const close=(a,b,tol=1e-10)=>assert(Math.abs(a-b)<tol,'balance '+a+' != '+b);
const withoutGeo=({geology,...rest})=>rest;
const withoutRates=({daily,...rest})=>rest;
test('climate-v3 starts at its published future boundary and reconstructs earlier spending without changing any old snapshot or rate',()=>{
 assert.deepEqual(source.chapters.slice(0,2),previous.chapters);
 assert.equal(source.epoch,previous.epoch);assert.equal(source.seed,previous.seed);assert.equal(source.worldId,previous.worldId);
 assert.deepEqual(source.genesis,previous.genesis);
 const old=createWorld(previous),w=createWorld(source);
 for(const d of [0,.001,.1,.25,.5,.75,.99999,1,1.01,1.25,1.5,1.99999])assert.deepEqual(withoutGeo(at(w,d)),at(old,d));
 assert.deepEqual(withoutRates(withoutGeo(at(w,2))),withoutRates(at(old,2)));
 assert.equal(at(w,1.999).daily.engine,'climate-v2');assert.equal(at(w,2).daily.engine,'climate-v3');
 const s=at(w,2);close(s.geology.gas,source.geology.gasMbarEq-at(old,0).daily.volatiles-at(old,1).daily.volatiles);
 close(s.geology.heat,source.geology.heatDegreeEq-at(old,0).daily.heat-at(old,1).daily.heat);
 assert(Math.abs(s.daily.volatiles-at(old,2).daily.volatiles)<.02);
 assert(Math.abs(s.daily.heat-at(old,2).daily.heat)<.01);
});
test('gas and heat budgets balance exactly, fall monotonically, and are exhausted without regeneration',()=>{
 const w=createWorld(source),start=at(w,0),horizon=6000;let previous=start,gasTotal=0,heatTotal=0,peakHeat=start.temp,peakPressure=start.pressure;
 for(let d=1;d<=horizon;d++){
   const s=at(w,d),r=previous.daily,g=previous.geology;
   assert(r.volatiles>=0&&r.heat>=0);assert(r.volatiles<=g.gas+1e-10&&r.heat<=g.heat+1e-10);
   assert(s.geology.gas>=0&&s.geology.gas<=g.gas);assert(s.geology.heat>=0&&s.geology.heat<=g.heat);
   close(g.gas-s.geology.gas,r.volatiles);close(g.heat-s.geology.heat,r.heat);
   if(d>2){close(r.volatiles-r.pressureLoss,s.pressure-previous.pressure);close(r.oxygenSource-r.oxygenSink,s.oxygenMbar-previous.oxygenMbar);
      assert(r.pressureEscape>0);assert(r.oxygenEscape>=0&&r.oxygenEscape<=r.pressureEscape);assert(r.gasActivity>=0&&r.gasActivity<=1&&r.heatActivity>=0&&r.heatActivity<=1);}
   close(r.heat+r.greenhouse+r.cooling,s.temp-previous.temp);
   if(g.gas===0)assert.equal(r.volatiles,0);if(g.heat===0)assert.equal(r.heat,0);
   assert(s.pressure>0&&s.oxygenMbar>=0&&s.oxygenMbar<=s.pressure);assert(Number.isFinite(s.temp)&&Number.isFinite(s.oxygenPct));
   for(const site of s.sites)assert(site.water>=0&&site.water<=1&&site.life>=0&&site.life<=1);
   gasTotal+=r.volatiles;heatTotal+=r.heat;peakHeat=Math.max(peakHeat,s.temp);peakPressure=Math.max(peakPressure,s.pressure);previous=s;
 }
 close(gasTotal,source.geology.gasMbarEq,1e-8);close(heatTotal,source.geology.heatDegreeEq,1e-8);
 assert.equal(previous.geology.gas,0);assert.equal(previous.geology.heat,0);
 assert(previous.temp<peakHeat&&previous.pressure<peakPressure);assert(previous.daily.pressure<0);
 const long=at(w,36525);assert.equal(long.geology.gas,0);assert.equal(long.geology.heat,0);assert(Number.isFinite(long.oxygenPct)&&long.pressure>0);
 const mid=at(w,45.31),a=at(w,45);close(mid.geology.gas,a.geology.gas-.31*a.daily.volatiles);close(mid.geology.heat,a.geology.heat-.31*a.daily.heat);
});
test('volcanic activity obeys remaining stock, backpressure, weather and conservation of escaping oxygen',()=>{
 const initial={gasMbarEq:260,heatDegreeEq:600},c={heat:1,volatiles:1},sites=SITES.map(()=>({water:0,life:0}));
 const s={temp:-63,pressure:20,oxygenMbar:.01,sites,geology:{gas:260,heat:600}};
 const full=volcanicAtmosphere(s,c,1,initial);
 const tiny=volcanicAtmosphere({...s,geology:{gas:.0001,heat:.0001}},c,1,initial);
 assert(tiny.volatiles<=.0001&&tiny.heatSupply<=.0001);assert(tiny.volatiles<full.volatiles&&tiny.heatSupply<full.heatSupply);
 const high=volcanicAtmosphere({...s,pressure:200},c,1,initial);assert.equal(high.volatiles,0);
 const empty=volcanicAtmosphere({...s,geology:{gas:0,heat:0}},c,1,initial);assert.equal(empty.volatiles,0);assert.equal(empty.heatSupply,0);assert.equal(empty.phototrophy,0);assert(empty.pressure<s.pressure);
 close(full.escape,(s.pressure+full.volatiles-full.oxidation)*ESCAPE_FRACTION);
 close(full.oxygenEscape,(s.oxygenMbar-full.oxidation)*ESCAPE_FRACTION);
});
test('frozen v3 cold, dry conditions can erode life and settlements and never predeclare future milestones',()=>{
 const old={water:.01,life:.8,complexity:.2,settled:true};
 const after=volcanicLocalStep(old,SITES[1],1,-63,10);
 assert(after.life<old.life&&after.complexity<old.complexity&&!after.settled);assert.equal(after.growth,0);
 const w=createWorld(v3Spec),late=at(w,6000);
 for(const key of ['deep-heat-empty','deep-gas-empty']){
  const event=late.notes.find(n=>n.key===key);assert(event);
  assert(!at(w,event.day-.01).notes.some(n=>n.key===key));assert(at(w,event.day).notes.some(n=>n.key===key));
 }
 const loss=late.notes.find(n=>n.key.startsWith('city-lost-'));assert(loss);assert(!at(w,loss.day-.01).notes.some(n=>n.key===loss.key));
 assert(at(w,720).sites.some(s=>s.settled));assert(!late.sites.some(s=>s.settled));assert(late.living<at(w,720).living);assert.equal(late.stage,0);
});
test('invalid finite-reserve configurations and retrograde rules are rejected',()=>{
 const bad=structuredClone(source);bad.geology.gasMbarEq=-1;assert.throws(()=>createWorld(bad));
 const missing=structuredClone(source);delete missing.geology;assert.throws(()=>createWorld(missing));
 const retro=structuredClone(source);retro.chapters.push({id:'retro',fromDay:10,engine:'climate-v2',heat:1,volatiles:1});assert.throws(()=>createWorld(retro));
 const tiny=structuredClone(source);tiny.geology.heatDegreeEq=.1;assert.throws(()=>at(createWorld(tiny),2));
});
