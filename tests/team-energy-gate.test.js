import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync as fs} from 'node:fs';
import {createHash} from 'node:crypto';
import {createWorld,DAY} from '../src/world.js';
import {energyDiagnostic,stepEnergyScenario} from '../src/energy.js';
import {solarAt} from '../src/solar.js';

// A diagnostic release may not become an active physical chapter. This is the
// exact published world configuration at Q-02 review, including genesis and
// finite stores, pinned so a later prospective chapter may deliberately evolve.
const raw=fs(new URL('./pre-energy-world.json',import.meta.url));
const config=JSON.parse(raw), at=(w,age)=>w.sample(w.epoch+age*DAY);
const close=(a,b,tol)=>assert(Math.abs(a-b)<=tol,`${a} != ${b}, tolerance ${tol}`);
const ages=[0,.12345,.8,1-1/DAY,1,1+1/DAY,1.05,4.7,43,105.3,365.25];

test('Q-02 diagnostic reads lived snapshots without inventing joules, watts or new chronology',()=>{
 assert.equal(createHash('sha256').update(raw).digest('hex'),'018c14b45a125d3ae5b058f081c26717d112c0eacd83787a8e8f403c49ed68f8');
 const w=createWorld(config),other=createWorld(config);
 const diagnostics=[];
 for(const age of [...ages].reverse()){
  const s=at(w,age),frozen=structuredClone(s);
  const d=energyDiagnostic(s,{lat:1,lon:159.6,sun:solarAt(w.epoch,w.epoch+age*DAY)});
  assert.deepEqual(s,frozen,'read-only function must not replace the input snapshot');
  assert.equal(d.scope,'read-only-diagnostic');assert.equal(d.model.engine,s.daily.engine);
  assert.equal(d.model.remainingHeatDegreeEq,s.geology.heat);assert.equal(d.model.directKPerEarthDay,s.daily.heat);
  assert.equal(d.model.greenhouseProxyKPerEarthDay,s.daily.greenhouse);assert.equal(d.model.coolingKPerEarthDay,s.daily.cooling);assert.equal(d.model.totalKPerEarthDay,s.daily.temperature);
  close(d.model.closureKPerEarthDay,0,1e-8);
  assert.equal(d.model.greenhouseBasis,age<1?'total-pressure':'co2-partial-pressure');
  assert.equal(d.model.co2ProxyKPerEarthDay,age<1?null:s.daily.greenhouse);
  assert.equal(d.unknown.worldNetToaWm2,null);assert.equal(d.unknown.geologicalWm2,null);assert.equal(d.unknown.reservoirJ,null);assert.equal(d.unknown.energyDeliveredToIceJm2,null);
  assert(Object.values(d.unknown).every(v=>v===null));
  assert.equal(s.living,0);assert(!s.notes.some(n=>/^(life-|city-|oxygen-bio)/.test(n.key)));diagnostics.push(d);
 }
 assert.notEqual(diagnostics[0].model.remainingHeatDegreeEq,diagnostics.at(-1).model.remainingHeatDegreeEq);
 for(const age of ages)assert.deepEqual(at(w,age),at(other,age),'query order and diagnostics must not change any original world sample');
});

test('Q-02 offline sensitivity experiment is a bounded distinct ledger, never a world tick',()=>{
 const p={irradianceWm2:586.2,bondAlbedo:.25,irAbsorptivity:.4,areaHeatCapacityJm2K:1.6e6,maxReleaseWm2:3},initial={surfaceK:210,reservoirJm2:9876543};
 const w=createWorld(config),before=at(w,.4);let state=structuredClone(initial),absorbed=0,emitted=0;
 let lastTransfer=0;
 // Mixed sub-day and large steps test independent accumulated, not merely
 // the reported residual, conservation over depletion and after it.
 for(let i=0;i<1450;i++){
  const dt=[120,3600,86400,172800,604800][i%5],r=stepEnergyScenario(state,p,dt);
  const qIn=p.irradianceWm2/4*(1-p.bondAlbedo)*dt,qOut=5.670374419e-8*(1-p.irAbsorptivity/2)*r.state.surfaceK**4*dt,dH=p.areaHeatCapacityJm2K*(r.state.surfaceK-state.surfaceK),dR=r.state.reservoirJm2-state.reservoirJm2;
  close(r.ledger.absorbedJm2,qIn,1e-8);close(r.ledger.emittedJm2,qOut,1e-6);close(dH+dR,qIn-qOut,2e-6);
  assert(r.state.reservoirJm2>=0&&r.state.reservoirJm2<=state.reservoirJm2);
  close(-dR,Math.min(state.reservoirJm2,p.maxReleaseWm2*dt),1e-8);
  assert(r.state.surfaceK>=0&&Number.isFinite(r.state.surfaceK));
  if(state.reservoirJm2===0)assert.equal(r.flux.geologicalTransferWm2,0);
  absorbed+=qIn;emitted+=qOut;lastTransfer+=-dR;state=r.state;
 }
 assert.equal(state.reservoirJm2,0);close(lastTransfer,initial.reservoirJm2,1e-7);
 close(p.areaHeatCapacityJm2K*(state.surfaceK-initial.surfaceK)+(state.reservoirJm2-initial.reservoirJm2),absorbed-emitted,.001);
 assert.deepEqual(at(w,.4),before);assert.deepEqual(config.chapters.map(c=>c.engine),['climate-v1','climate-v5']);
});
