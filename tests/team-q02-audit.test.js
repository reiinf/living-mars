import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {energyConstraintsDiagnostic} from '../src/energy-constraints.js';
const spec=JSON.parse(fs.readFileSync(new URL('./pre-energy-world.json',import.meta.url)));
// Re-run the real retained 0.8.1 branch over 100 years. This checks every
// reported day, not the helper's own synthetic fixtures or one lucky example.
test('Q02-b independent audit of 109575 local daily phase/heat ledgers, all six transfer directions',()=>{
 const w=createWorld(spec),seen=new Set();let count=0,maxClosure=0,maxLatent=0;
 const coefficients={melt:334000,freeze:-334000,evaporation:2500000,condensation:-2500000,sublimation:2834000,deposition:-2834000};
 for(const age of [0,.475,1-1/DAY]){const q=energyConstraintsDiagnostic(w.sample(w.epoch+age*DAY));assert.equal(q.hydrology,null);assert.equal(q.analogue.actualReservoirJ,null);assert.equal(q.regolith.actualWorldHeatCapacityJm2K,null);}
 for(let day=1;day<=36525;day++){
  const s=w.sample(w.epoch+day*DAY),q=energyConstraintsDiagnostic(s);assert.equal(q.hydrology.seconds,86400);assert.equal(q.hydrology.globalCouplingJ,null);assert.equal(q.hydrology.co2PhaseHeatJm2,null);
  for(let i=0;i<3;i++){
   const src=s.hydrology.sites[i],row=q.hydrology.sites[i];assert.equal(row.scope,'local-model-complete-earth-day');assert.equal(row.sourceAttributionToGeologyJm2,null);
   let latent=0,positive=0,negative=0;
   for(const [name,coefficient] of Object.entries(coefficients)){
    const f=src.flows[name],term=f*coefficient;assert(Number.isFinite(f)&&f>=0);assert(Math.abs(row.heatJm2[name]-term)<1e-7);latent+=term;positive+=Math.max(0,term);negative+=Math.max(0,-term);if(f>1e-10)seen.add(name);
   }
   const energy=src.energy,independent=energy.boundaryHeatMJ*1e6-energy.sensibleHeatMJ*1e6-latent,latentIndependent=energy.latentHeatMJ*1e6-latent;
   assert(Math.abs(row.phaseAbsorbedJm2-positive)<1e-6&&Math.abs(row.phaseReleasedJm2-negative)<1e-6);
   assert(Math.abs(row.closureJm2-independent)<1e-6&&Math.abs(row.latentClosureJm2-latentIndependent)<1e-6);
   maxClosure=Math.max(maxClosure,Math.abs(independent));maxLatent=Math.max(maxLatent,Math.abs(latentIndependent));count++;
  }
  assert.equal(s.living,0);
 }
 assert.equal(count,109575);assert.equal(seen.size,6);assert(maxClosure<1e-6&&maxLatent<1e-6,`max closure ${maxClosure}, latent ${maxLatent}`);
 // At a fractional cursor these are the full selected step's ledgers, never
 // a falsely measured stock or rate since the beginning of that date.
 const a=w.sample(w.epoch+43*DAY),b=w.sample(w.epoch+43.61*DAY);assert.notDeepEqual(a.hydrology.sites.map(s=>s.liquid),b.hydrology.sites.map(s=>s.liquid));assert.deepEqual(energyConstraintsDiagnostic(a).hydrology,energyConstraintsDiagnostic(b).hydrology);
});
