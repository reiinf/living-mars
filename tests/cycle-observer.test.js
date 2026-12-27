import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createWorld,DAY,SITES} from '../src/world.js';
import {cycleSample,archiveLabel} from '../src/cycles/input.js';
import {polarFrostDiagnostic,saturation} from '../src/cycles/polar.js';
import {calculate} from '../src/cycles/worker.js';
const spec=JSON.parse(fs.readFileSync(new URL('../docs/research/frozen-v7/data/world.json',import.meta.url)));const w=createWorld(spec),at=d=>w.sample(w.epoch+d*DAY);
const close=(a,b,tol=1e-8)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<tol,'not close: '+a+' / '+b);
test('polar snapshot diagnoses threshold from partial pressure, not bulk or column gas',()=>{
 const s=at(44.5),data=polarFrostDiagnostic(cycleSample(s,1).polar);
 assert.equal(data.pCO2Mbar,s.atmosphere.diagnostics.species.co2.partialMbar);assert.notEqual(data.pCO2Mbar,s.pressure);
 close(saturation(data.frostK),data.pCO2Mbar,1e-7);assert.equal(data.affectsWorld,false);assert.equal(data.massKg,null);assert.equal(data.bands.length,4);
 assert.ok(data.bands.every(x=>x.minK<=x.nominalK&&x.nominalK<=x.maxK));
 assert.equal(polarFrostDiagnostic({pCO2Mbar:6}).status,'threshold-only');
 assert.equal(polarFrostDiagnostic(cycleSample({age:1},0).polar).status,'unavailable');
});
test('uses current stocks/pressure only, never next stored state, notes or inferred missing phase',()=>{
 const s=at(44.5),i=1,h=s.hydrology.sites[i],used=new Set();
 const denied=new Set(['daily','notes','flows','energy','readiness','sites']); // top-level sites is not hydrology.sites
 const frame=new Proxy(s,{get(o,k){if(denied.has(k))throw Error('forbidden consumer '+k);used.add(k);return o[k];}});
 const d=cycleSample(frame,i);assert.equal(d.water.age,44.5);assert.equal(d.water.liquid,h.liquid);
 assert.deepEqual(Object.keys(d.water).sort(),['age','groundTempC','ice','liquid','p','t','vapor']);
 assert.equal(cycleSample({age:0,hydrology:{sites:[{ice:0,liquid:0,vapor:null,diagnostics:{localTempC:-60,localPressureMbar:6}}]}},0).water,null);
 assert.equal(archiveLabel(44.5),'День 45 · 12:00 модели');
});
test('a pinned case both ways: retained water at equal area, not new stock or world event',()=>{
 const s=at(44.5),initial=structuredClone(s),input=cycleSample(s,1);
 const r=calculate({site:SITES[1],snapshot:input.water,days:30});
 close(r.startingWaterKg,24);close(r.withWind.toSouthKg,.0228056,1e-6);close(r.withWind.toNorthKg,0);close(r.withWind.retainedIceKg[1],12.0154,.0001);
 assert.equal(r.withoutWind.grossTransferredKg,0);
 for(const b of [r.withWind,r.withoutWind]){close(b.totalClosingKg,24);close(b.netToSouthKg,b.toSouthKg-b.toNorthKg);assert.ok(b.closing.every(c=>c.iceKg>=0&&c.liquidKg>=0&&c.vaporKg>=0));}
 assert.deepEqual(s,initial);assert.deepEqual(at(44.5),initial);
});
for(const [i,d,h] of [[0,0,1],[1,44.5,687],[2,365,30]])test('selected fixture with fixed forcing '+[i,d,h],()=>{
 const input=cycleSample(at(d),i),r=calculate({site:SITES[i],snapshot:input.water,days:h});
 for(const b of [r.withWind,r.withoutWind])close(b.totalClosingKg,r.startingWaterKg,1e-8);
 assert.equal(r.heldLocalPressureMbar,input.water.p);assert.equal(r.heldTempC,input.water.t);assert.equal(r.archivedAge,d);assert.equal(r.durationEarthDays,h);
});
test('refuses outside duration instead of inventing a zero',()=>{assert.throws(()=>calculate({site:SITES[1],snapshot:cycleSample(at(0),1).water,days:700}));});
