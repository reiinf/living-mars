import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {DAY,createWorld,SITES} from '../src/world.js';
import {heightAt} from '../src/elevation.js';
import {COLUMN_HEIGHT_M,nearSurfacePressure,localWaterStep,LIQUID_REPORT_FLOOR} from '../src/hydroclimate.js';
import {HYDROLOGY_SITES} from '../src/hydrology.js';
const spec=JSON.parse(fs.readFileSync(new URL('./pre-atmosphere-world.json',import.meta.url)));
const old=JSON.parse(fs.readFileSync(new URL('./pre-hydrology-world.json',import.meta.url)));
const load=()=>createWorld(spec),at=(w,d)=>w.sample(w.epoch+d*DAY);
const close=(a,b,tol=1e-8)=>assert(Math.abs(a-b)<tol,'balance '+a+' != '+b);

test('the v4 dry migration retains the entire v3 prefix and is an identity of all previous samples',()=>{
 const w=load(),prev=createWorld(old),{chapters,...newBase}=spec,{chapters:prior,...oldBase}=old;
 assert.deepEqual(newBase,oldBase);assert.deepEqual(chapters.slice(0,-1),prior);
 assert.equal(chapters.at(-1).fromDay,3);assert.equal(chapters.at(-1).engine,'climate-v4');
 for(const day of [0,.5,.9999999,1,1.875,2,2.25,2.99,3-1/DAY]) assert.deepEqual(at(w,day),at(prev,day));
 const {daily:d,hydrology:h,...s}=at(w,3),{daily:before,...was}=at(prev,3);
 assert.deepEqual(s,was);assert.equal(before.engine,'climate-v3');assert.equal(d.engine,'climate-v4');assert.equal(h.fromDay,3);
 h.sites.forEach((v,i)=>{assert.equal(v.liquid,0);assert.equal(v.vapor,0);assert.equal(v.ice,HYDROLOGY_SITES[SITES[i].id].iceKgM2);assert.equal(v.readiness.liquidEndpoints,0);});
 // The legacy percentage cannot be given a mass without a declared migration.
 const regional={water:.01,life:0,complexity:0,settled:false};
 assert.throws(()=>localWaterStep(regional,SITES[0],3,-60,-59,8),/отдельный переход/);
});
test('local pressure depends on measured relief and a temperature in kelvin, not on camera or UI choices',()=>{
 const grid=fs.readFileSync(new URL('../assets/mola-height.bin',import.meta.url));
 for(const site of SITES)close(heightAt(grid,site.lat,site.lon),COLUMN_HEIGHT_M[site.id],.01);
 const p=10,tC=-63,pAt=z=>nearSurfacePressure(p,tC,z);
 close(pAt(0),p);assert(pAt(COLUMN_HEIGHT_M.hellas)>pAt(COLUMN_HEIGHT_M.valles)&&pAt(COLUMN_HEIGHT_M.valles)>p);
 assert(pAt(COLUMN_HEIGHT_M.olympus)<p/2);close(pAt(1000)*pAt(-1000),p*p);
 assert(nearSurfacePressure(p,tC+20,COLUMN_HEIGHT_M.olympus)>pAt(COLUMN_HEIGHT_M.olympus));
 assert.throws(()=>nearSurfacePressure(p,-274,0));assert.throws(()=>nearSurfacePressure(-1,tC,0));
 const s=at(load(),3);for(let i=0;i<3;i++){const diag=s.hydrology.sites[i].diagnostics;
 close(diag.localPressureMbar,nearSurfacePressure(s.pressure,s.temp,COLUMN_HEIGHT_M[SITES[i].id]));
 close(s.daily.regions[i].localPressureMbar,nearSurfacePressure(s.daily.pressureAfter,s.daily.tempAfter,COLUMN_HEIGHT_M[SITES[i].id]));
 close(diag.localTempC,s.temp+SITES[i].warmth+3*Math.sin(s.day*.14+SITES[i].lat*.024));}
});
test('interpolated stock, daily phases, consecutive observations and unknown biology stay distinct',()=>{
 const w=load();let foundLiquid=false;
 for(let d=3;d<1500;d++){
  const a=at(w,d),b=at(w,d+1),mid=at(w,d+.4);
  for(let i=0;i<3;i++){
   const h=a.hydrology.sites[i],n=b.hydrology.sites[i],f=h.flows,m=mid.hydrology.sites[i];
   close(n.ice-h.ice,f.freeze+f.deposition-f.melt-f.sublimation);
   close(n.liquid-h.liquid,f.melt+f.condensation-f.freeze-f.evaporation);
   close(n.vapor-h.vapor,f.evaporation+f.sublimation-f.condensation-f.deposition);
   for(const k of ['ice','liquid','vapor','groundTempC'])close(m[k],h[k]+.4*(n[k]-h[k]));
   assert.equal(h.readiness.ready,null);assert.equal(h.readiness.seedEnabled,false);
   assert.equal(h.readiness.chemistryAssessed,false);assert.equal(h.readiness.energyAssessed,false);
   assert.equal(h.readiness.replicatorObserved,false);assert.equal(a.sites[i].life,0);assert(!a.sites[i].settled);
   assert.equal(n.readiness.waterPresent,n.liquid>=LIQUID_REPORT_FLOOR);
   assert.equal(n.readiness.liquidEndpoints,n.liquid>=LIQUID_REPORT_FLOOR?h.readiness.liquidEndpoints+1:0);
   assert.equal(m.readiness.liquidEndpoints,h.readiness.liquidEndpoints);assert.equal(a.daily.regions[i].seedPp,0);
   if(n.readiness.waterPresent)foundLiquid=true;
  }
  assert.equal(a.daily.oxygenSource,0);assert(!a.notes.some(n=>/^(life-|city-|oxygen-bio)/.test(n.key)));
 }
 // No assertion that a particular world MUST support fluid by a given date.
 // In this fixture, if it did, check that the journal didn't report it early.
 if(foundLiquid){const event=at(w,1500).notes.find(n=>n.key.startsWith('column-liquid-'));assert(event);
 assert(!at(w,event.day-1/DAY).notes.some(n=>n.key===event.key));}
 const first=at(w,4),again=at(w,4);first.hydrology.sites[0].diagnostics.reason='tampered';first.hydrology.sites[0].flows.melt=77;
 assert.deepEqual(at(w,4),again);
});
test('a dry snapshot never borrows tomorrow’s salt or wet area; every interpolated film has a stock',()=>{
 const w=load(),hellas=1,a=at(w,43).hydrology.sites[hellas];
 assert.equal(a.liquid,0);assert(a.flows.melt>0);
 assert.equal(a.diagnostics.waterActivity,null);assert.equal(a.diagnostics.saltDissolved,0);
 assert.equal(a.diagnostics.poreRetainedKgM2,0);assert.equal(a.diagnostics.exposedLiquidKgM2,0);
 assert.equal(a.diagnostics.boundaryHeatMJ,undefined);close(a.energy.boundaryHeatMJ,a.energy.latentHeatMJ+a.energy.sensibleHeatMJ);
 for(const d of [43.01,43.5,59.22,104.99,105,105.3,105.99,900.36]){
  const frame=at(w,d);
  for(const [i,h] of frame.hydrology.sites.entries()){
   const p=HYDROLOGY_SITES[SITES[i].id],x=h.diagnostics;
   close(x.poreRetainedKgM2+x.exposedLiquidKgM2,h.liquid);
   close(frame.sites[i].water,Math.min(p.maxWetFraction,x.exposedLiquidKgM2/p.filmDepthKgM2));
   close(h.coverage,frame.sites[i].water);
  }
  close(frame.wet,frame.sites.reduce((n,r)=>n+r.water,0)/3);
 }
});
test('a later v4 parameter chapter changes subsequent rates without restarting its finite inventory',()=>{
 const altered=structuredClone(spec);altered.chapters.push({id:'counterfactual-in-test',fromDay:27,engine:'climate-v4',heat:0,volatiles:0});
 const a=load(),b=createWorld(altered);for(const d of [0,.5,2.9,3,7,26.99])assert.deepEqual(at(a,d),at(b,d));
 const before=at(a,27),after=at(b,27);assert.equal(before.hydrology.fromDay,3);assert.equal(after.hydrology.fromDay,3);
 for(let i=0;i<3;i++){for(const key of ['ice','liquid','vapor','groundTempC'])assert.equal(before.hydrology.sites[i][key],after.hydrology.sites[i][key]);}
 assert.deepEqual(before.notes,after.notes);assert.notEqual(before.daily.volatiles,after.daily.volatiles);
 const beforeNext=at(a,28),afterNext=at(b,28);assert.notEqual(beforeNext.temp,afterNext.temp);assert.notEqual(beforeNext.pressure,afterNext.pressure);
});
