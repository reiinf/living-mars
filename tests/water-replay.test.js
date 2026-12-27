import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createWorld,DAY,SITES} from '../src/world.js';
import {HYDROLOGY_SITES} from '../src/hydrology.js';
import {createWaterReplay} from '../src/water-replay.js';
import {compareObservations} from '../src/comparison.js';
import {ESTIMATE_AVAILABLE_FROM as E,scenarioPreview} from '../src/laboratory.js';
const spec=JSON.parse(readFileSync(new URL('./pre-energy-world.json',import.meta.url)));
const w=createWorld(spec),epoch=w.epoch,V=epoch+DAY,replay=createWaterReplay(w,spec);
// Independent checked first-day endpoints; masses in kg/m²; energies in MJ/m².
const expected=[
 [8,.0011240418271788412,-45.770079461953394,.003185534538224836],
 [24,.0011497910066376744,-43.45284564706512,.0032585077128116694],
 [2,.00018257851476470905,-73.37895335223918,.0005174275108431855]
];
const near=(x,y,tol=1e-12)=>assert(Math.abs(x-y)<=tol,`${x} ≠ ${y}`);
test('published cold first day: same finite water budget, no wetting; checked sublimation and energy for every site',()=>{
 for(const [i,g] of SITES.entries()){
  const [total,gas,ground,latent]=expected[i],C=HYDROLOGY_SITES[g.id].heatCapacityMJ;
  near(replay.endVapor(i),gas);
  const a=replay.column(w.sample(epoch),i),b=replay.column(w.sample(V-1),i),f=(DAY-1)/DAY;
  assert.equal(a.ice,total);assert.equal(a.vapor,0);assert.equal(a.liquid,0);
  near(b.vapor,gas*f);near(b.ice+b.vapor,total);near(b.groundTempC,a.groundTempC+f*(ground-a.groundTempC));
  assert.equal(b.liquid,0);assert.equal(b.coverage,0);assert.equal(b.readiness.seedEnabled,false);
  near(b.energy.latentHeatMJ,latent,1e-14);near(b.energy.latentHeatMJ,2.834*gas);near(b.energy.boundaryHeatMJ,b.energy.sensibleHeatMJ+b.energy.latentHeatMJ);
  near(b.energy.sensibleHeatMJ,C*(ground-a.groundTempC));
 }
});
test('reconstruction observes the exact selected fraction and historical weather, independent of gas estimate rollout and direction',()=>{
 const g=SITES[2],f=HYDROLOGY_SITES.olympus;
 for(const t of [epoch,V-1,E-1,E,E+1,epoch+DAY/8,E-1,epoch]){
  const a=w.sample(t),x=replay.column(a,2);
  assert.equal(replay.column(a,3),null);assert(!a.hydrology);assert(!a.atmosphere);
  near(x.vapor,(t-epoch)/DAY*expected[2][1]);near(x.ice+x.vapor,2);
  const P=a.pressure*Math.exp(-3.71*19443.75/(188.9*(a.temp+273.15)));
  near(x.diagnostics.localPressureMbar,P);near(x.diagnostics.localTempC,a.temp+g.warmth+3*Math.sin(a.age*.14+g.lat*.024));
  near(x.diagnostics.vaporPartialMbar,P*x.vapor/(f.dryGasMolM2*.01801528+x.vapor));
  assert.equal(Boolean(scenarioPreview(a,{ms:t})),t>=E); // the water estimate cannot reveal a gas mixture
 }
});
test('boundary is not a physical loss: V reopens from ice + fresh local temperature, while old estimate is unmodified',()=>{
 for(let i=0;i<3;i++){
  const old=replay.column(w.sample(V-1),i),v=w.sample(V),plus=w.sample(V+1);
  assert(old.vapor>0);assert.equal(replay.column(v,i),null);assert.equal(replay.column(plus,i),null);
  const x=v.hydrology.sites[i],y=plus.hydrology.sites[i];
  assert.equal(x.vapor,0);assert.equal(x.ice,expected[i][0]);assert.equal(x.liquid,0);near(x.groundTempC,x.diagnostics.localTempC);
  assert.notEqual(x.groundTempC,old.groundTempC);assert(y.vapor>0&&y.vapor<old.vapor/1000000);
 }
});
test('A/B reconstruction pairs can be compared explicitly; from reconstruction to ledger there is no numeric delta',()=>{
 for(const i of [0,1,2])for(const [t,u,tag] of [[epoch,E-1,'estimated'],[E-1,E+1,'estimated'],[E+1,E-1,'estimated'],[V-1,V,'incomparable'],[V,V-1,'incomparable'],[V,V+1,'comparable']]){
  const x=compareObservations(w.sample(t),t,w.sample(u),u,i,replay),q=x.water.find(y=>y.id==='vapor');
  assert(x.water.every(y=>y.status===tag));
  if(tag==='estimated'){near(q.delta,(u-t)/DAY*expected[i][1]);assert.equal(q.a.source,'reconstruction');}
  else if(tag==='incomparable')assert(x.water.every(y=>y.delta===null));
  if(t<E||u<E)assert(x.gas.every(y=>y.status==='unknown'));
 }
});
test('does not invent retrospective stocks for other chapters or positive wetness / life',()=>{
 const configs=[[],[spec.chapters[0]],[spec.chapters[0],{...spec.chapters[1],fromDay:10}]];
 for(const chapters of configs)assert.equal(createWaterReplay(w,{...spec,chapters}),null);
 const warm={...spec,genesis:{temperatureC:5,pressureMbar:150}};assert.equal(createWaterReplay(createWorld(warm),warm),null);
});
test('no effect on world samples, local chemistry, atmospheric stocks, opening temperatures, or journal on out-of-order access',()=>{
 const independent=createWorld(spec);
 for(const t of [epoch,V+DAY*500.27,E-1,V-1,V,V+1,epoch+DAY*.125,V+DAY*20.8,epoch]){
  const x=w.sample(t),copy=structuredClone(x);
  for(let i=0;i<3;i++){
   const h=replay.column(x,i);if(h){h.ice=NaN;h.energy.latentHeatMJ=Infinity;h.flows.sublimation=100;}
  }
  assert.deepEqual(x,copy);assert.deepEqual(w.sample(t),independent.sample(t));
 }
});
