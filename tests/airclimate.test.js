import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync as fs} from 'node:fs';
import {DAY,SITES,createWorld} from '../src/world.js';
import {CO2_REFERENCE_PARTIAL_MBAR} from '../src/airclimate.js';
import {COLUMN_HEIGHT_M,nearSurfacePressure} from '../src/hydroclimate.js';
import {ATMOSPHERE_SPECIES} from '../src/atmosphere.js';
const source=JSON.parse(fs(new URL('./pre-merged-v5-world.json',import.meta.url)));
const old=JSON.parse(fs(new URL('./pre-atmosphere-world.json',import.meta.url)));
const at=(w,t)=>w.sample(w.epoch+t*DAY);
const close=(a,b,tol=1e-8)=>assert(Math.abs(a-b)<=tol,`balance ${a} != ${b}`);
const sum=o=>Object.values(o).reduce((a,b)=>a+b,0);
test('V opens a measurement ledger prospectively without a second impulse or earlier reconstruction',()=>{
 const w=createWorld(source),before=createWorld(old),{chapters,...next}=source,{chapters:prior,...was}=old;
 assert.deepEqual(next,was);assert.deepEqual(chapters.slice(0,-1),prior);
 assert.deepEqual(chapters.at(-1),{id:'species-ledger',fromDay:4,engine:'climate-v5',heat:1,volatiles:1});
 at(w,100);for(const d of [0,.5,1.9,2,2.1,3,3.8,4-1/DAY]) assert.deepEqual(at(w,d),at(before,d));
 const a=at(w,4),b=at(before,4);
 for(const k of ['day','age','temp','pressure','oxygenMbar','oxygenPct','geology','sites','stage','wet','living','notes'])assert.deepEqual(a[k],b[k],k);
 for(let i=0;i<3;i++){for(const k of ['ice','liquid','vapor','groundTempC','coverage','readiness'])assert.deepEqual(a.hydrology.sites[i][k],b.hydrology.sites[i][k],k);}
 assert.equal(a.atmosphere.fromDay,4);assert.equal(a.geochemistry.sites.length,3);
 assert.equal(sum(a.atmosphere.state.bound),0);assert.equal(sum(a.atmosphere.state.escaped),0);
 close(sum(a.atmosphere.state.deep),b.geology.gas);close(a.atmosphere.diagnostics.oxygenMbar,b.oxygenMbar);
});
test('mass interpolation and species partial pressures jointly drive the V snapshot, daily heat and local pressure',()=>{
 const w=createWorld(source),keys=Object.keys(ATMOSPHERE_SPECIES),opening=at(w,4).atmosphere.state;
 for(const d of [4,5,12,43,105,250,1000,2500]){
  const a=at(w,d),b=at(w,d+1),mid=at(w,d+.31),daily=a.daily;
  for(const s of [a,mid,b]){
   const {state,diagnostics:x}=s.atmosphere;close(sum(state.air),s.pressure);close(sum(state.deep),s.geology.gas);
   close(sum(Object.fromEntries(keys.map(k=>[k,x.species[k].partialMbar]))),s.pressure);
   const n=keys.reduce((total,k)=>total+state.air[k]/ATMOSPHERE_SPECIES[k].molarMass,0);
   close(x.meanMolarMass,s.pressure/n);close(x.oxygenMbar,s.oxygenMbar);close(s.oxygenPct,100*x.species.o2.moleFraction);
   for(const k of keys){
    const y=x.species[k];
    close(y.partialMbar,s.pressure*state.air[k]/ATMOSPHERE_SPECIES[k].molarMass/n);
    close(y.kgM2,state.air[k]*100/3.71);
    for(const pool of ['air','deep','bound','escaped'])assert(state[pool][k]>=0);
    close(['air','deep','bound','escaped'].reduce((n,r)=>n+state[r][k],0),['air','deep','bound','escaped'].reduce((n,r)=>n+opening[r][k],0));
   }
   for(let i=0;i<3;i++){
    const h=s.hydrology.sites[i],g=s.geochemistry.sites[i];
    close(h.diagnostics.localPressureMbar,nearSurfacePressure(s.pressure,s.temp,COLUMN_HEIGHT_M[SITES[i].id],x.meanMolarMass));
    assert.equal(h.readiness.ready,null);assert.equal(h.readiness.replicatorObserved,false);assert.equal(g.ready,null);
    assert.equal(s.sites[i].life,0);assert.equal(s.sites[i].settled,false);
   }
   assert.equal(s.daily.oxygenSource,0);assert(!s.notes.some(n=>/^(life-|city-|oxygen-bio)/.test(n.key)));
  }
  for(const k of keys){
   const f=a.atmosphere.flows,as=a.atmosphere.state,bs=b.atmosphere.state,ms=mid.atmosphere.state;
   close(bs.air[k]-as.air[k],f.degassed[k]-f.bound[k]-f.escaped[k]);
   for(const [pool,flow,sign] of [['deep','degassed',-1],['bound','bound',1],['escaped','escaped',1]])close(bs[pool][k]-as[pool][k],sign*f[flow][k]);
   for(const pool of ['air','deep','bound','escaped'])close(ms[pool][k],as[pool][k]+.31*(bs[pool][k]-as[pool][k]));
  }
  close(daily.volatiles-daily.pressureLoss,daily.pressure);close(daily.heat+daily.greenhouse+daily.cooling,daily.temperature);
  close(daily.oxygenSource+daily.oxygenMixingDelta-daily.oxygenSink,daily.oxygenMbar);
  close(daily.greenhouseCO2Mbar,b.atmosphere.diagnostics.species.co2.partialMbar);
  close(daily.greenhouse,.017*(daily.greenhouseCO2Mbar-CO2_REFERENCE_PARTIAL_MBAR)*.012*daily.weather);
 }
 const last=at(w,36525);assert.equal(last.geology.gas,0);assert.equal(last.geology.heat,0);
 assert.equal(last.daily.volatiles,0);assert.equal(last.daily.heat,0);assert(last.pressure>0&&Number.isFinite(last.temp));
});
test('configured future V reductions never restart a gas pool or alter previously sampled states',()=>{
 const future=structuredClone(source);future.chapters.push({id:'counterfactual-in-test',fromDay:40,engine:'climate-v5',heat:0,volatiles:0});
 const a=createWorld(source),b=createWorld(future);
 for(const t of [0,.8,4.2,15,39.999])assert.deepEqual(at(a,t),at(b,t));
 const x=at(a,40),y=at(b,40);assert.deepEqual(x.atmosphere.state,y.atmosphere.state);assert.deepEqual(x.notes,y.notes);
 assert.equal(y.daily.volatiles,0);assert.equal(y.daily.heat,0);assert.notEqual(at(a,41).pressure,at(b,41).pressure);
 const sample=at(a,55),copy=structuredClone(sample);sample.atmosphere.state.air.co2=999;sample.atmosphere.flows.degassed.co2=999;sample.geochemistry.sites[0].ready=true;
 assert.deepEqual(at(a,55),copy);
});
