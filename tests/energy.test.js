import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {DAY, createWorld} from '../src/world.js';
import {solarAt} from '../src/solar.js';
import {energyDiagnostic, globalShortwave, solarAtDistanceRatio, greyEquilibriumK, stepEnergyScenario,
  scalePatchToPlanet, iceMeltCeiling, STEFAN_BOLTZMANN as SIGMA, MARS_AREA_M2} from '../src/energy.js';
const earthDay = 86_400;
const p = Object.freeze({irradianceWm2:586.2, bondAlbedo:.25, irAbsorptivity:.15, areaHeatCapacityJm2K:400_000, maxReleaseWm2:5});
const near = (a,b,tol=1e-8)=>assert(Math.abs(a-b)<=tol, `${a} vs ${b}, tolerance=${tol}`);
const read = file=>JSON.parse(readFileSync(new URL(file,import.meta.url)));
const freezeDeep = obj=>{Object.freeze(obj);for(const v of Object.values(obj))if(v && typeof v==='object'&&!Object.isFrozen(v))freezeDeep(v);return obj;};
test('S/4 and albedo partition at the top; no double division of an annual global observation',()=>{
  const q = globalShortwave(586.2,.25);
  near(q.globalMeanIncomingWm2,146.55); near(q.globalMeanReflectedWm2,36.6375); near(q.globalMeanAbsorbedWm2,109.9125);
  for(const a of [0,.23,.25,.26,1]){
    const f=globalShortwave(586.2,a);near(f.globalMeanAbsorbedWm2+f.globalMeanReflectedWm2,f.globalMeanIncomingWm2);
  }
  near(globalShortwave(586.2,1).globalMeanAbsorbedWm2,0);
  near(solarAtDistanceRatio(2),solarAtDistanceRatio(1)/4);
  near(solarAtDistanceRatio(.5),solarAtDistanceRatio(1)*4);
});
test('read-only diagnostics use the selected instant, retain legacy attribution and never claim a physical heat stock',()=>{
  const world = createWorld(read('./pre-energy-world.json'));
  for(const days of [0,.26,.92,1,1.1,70,369]){
    const time=world.epoch+days*DAY, s=world.sample(time), before=structuredClone(s);
    freezeDeep(s);
    const sun=solarAt(world.epoch,time);
    const q=energyDiagnostic(s,{lat:sun.lat,lon:sun.lon,sun});
    const night=energyDiagnostic(s,{lat:-sun.lat,lon:sun.lon+180,sun});
    near(q.shortwave.localIncomingWm2,586.2); assert.equal(night.shortwave.localIncomingWm2,0);
    assert.equal(q.reference.annualEmittedWm2,111.7); assert.equal(q.reference.annualEmittedUncertaintyWm2,2.4);
    assert.equal(q.reference.annualIncomingWm2,147.24);
    assert.equal(q.model.remainingHeatDegreeEq,s.geology.heat); near(q.model.closureKPerEarthDay,0);
    assert.equal(q.model.greenhouseBasis,days<1?'total-pressure':'co2-partial-pressure');
    assert.equal(q.model.co2ProxyKPerEarthDay,days<1?null:s.daily.greenhouse);
    assert.equal(energyDiagnostic(s).shortwave.localIncomingWm2,null);
    assert(Object.values(q.unknown).every(x=>x===null));
    assert.deepEqual(s,before); assert.deepEqual(world.sample(time),before);
  }
});
test('grey-layer OLR end members and analytic equilibrium are stationary across solver time-steps',()=>{
  for(const e of [0,.15,.5,1]){
    const cfg={...p,irAbsorptivity:e},t=greyEquilibriumK(cfg),asr=586.2*.75/4;
    near(t, (asr/(SIGMA*(1-e/2)))**.25);
    for(const seconds of [0,1,earthDay,88_775,365*earthDay]){
      const r=stepEnergyScenario({surfaceK:t,reservoirJm2:0},cfg,seconds);
      near(r.state.surfaceK,t,1e-11); near(r.flux.outgoingWm2,asr);
      near(r.ledger.closureJm2,0,1e-6);
    }
  }
  near(greyEquilibriumK({...p,irAbsorptivity:0}),209.8258,.001);
  near(greyEquilibriumK({...p,irAbsorptivity:1}),249.5263,.001);
  const twoSites=SIGMA*(180**4+240**4)/2,uniform=SIGMA*210**4;
  assert(twoSites>uniform+13,'uniform sphere is not the observed area average of T^4');
});
test('TOA vs internal transfer and Earth-day vs sol accounting; no free heat after depletion',()=>{
  const cfg={...p,irradianceWm2:4,bondAlbedo:0,maxReleaseWm2:1_000};
  for(const seconds of [earthDay,88_775]){
    const a=stepEnergyScenario({surfaceK:220,reservoirJm2:.1},cfg,seconds);
    assert.equal(a.ledger.absorbedJm2,seconds);assert.equal(a.ledger.internalTransferJm2,.1);
    assert.equal(a.ledger.reservoirDeltaJm2,-.1);assert.equal(a.state.reservoirJm2,0);
    near((a.ledger.surfaceStorageDeltaJm2+a.ledger.reservoirDeltaJm2)/seconds,a.flux.netToaWm2);
    near(a.ledger.emittedJm2,a.flux.outgoingWm2*seconds);
    const b=stepEnergyScenario(a.state,cfg,seconds);assert.equal(b.ledger.internalTransferJm2,0);
    assert.equal(b.ledger.absorbedJm2,seconds,'empty geology does not turn off the Sun');
  }
  const tiny=stepEnergyScenario({surfaceK:220,reservoirJm2:1e16}, {...cfg,maxReleaseWm2:.1},1);
  assert.equal(tiny.ledger.internalTransferJm2,0,'smaller than a representable stock debit: no free heat');
  assert.equal(tiny.state.reservoirJm2,1e16);
  const rounded=stepEnergyScenario({surfaceK:220,reservoirJm2:1e16},{...cfg,maxReleaseWm2:3},1);
  assert.equal(rounded.ledger.internalTransferJm2,2);assert.equal(rounded.state.reservoirJm2,1e16-2);
});
test('negative controls: reflective, dark, isolated finite reservoir; finite pulse cannot maintain warming indefinitely',()=>{
  for(const cfg of [{...p,bondAlbedo:1},{...p,irradianceWm2:0}]){
    const r=stepEnergyScenario({surfaceK:200,reservoirJm2:10}, {...cfg,maxReleaseWm2:0},365*earthDay);
    assert(r.state.surfaceK<200&&r.state.surfaceK>0); assert.equal(r.ledger.absorbedJm2,0); assert.equal(r.state.reservoirJm2,10);
    const zero=stepEnergyScenario({surfaceK:0,reservoirJm2:0},cfg,earthDay);
    assert.equal(zero.state.surfaceK,0);assert.equal(zero.flux.outgoingWm2,0);
  }
  const t=greyEquilibriumK(p),initial=8_640_000; let s={surfaceK:t,reservoirJm2:initial},max=t,released=0;
  for(let i=0;i<365;i++){
    const r=stepEnergyScenario(s,p,earthDay);s=r.state;max=Math.max(max,s.surfaceK);
    released+=r.ledger.internalTransferJm2;near(r.ledger.closureJm2,0,2e-7);
  }
  assert(max>t+1); near(s.surfaceK,t,1e-9); near(released,initial); assert.equal(s.reservoirJm2,0);
});
test('end-member sensitivity, area weighting and global vs local heat (no assumed crater footprint)',()=>{
  assert(greyEquilibriumK({...p,bondAlbedo:.23})>greyEquilibriumK({...p,bondAlbedo:.26}));
  assert(greyEquilibriumK({...p,irAbsorptivity:.5})>greyEquilibriumK({...p,irAbsorptivity:.15}));
  const full=scalePatchToPlanet({reservoirJ:1e12,heatedAreaM2:MARS_AREA_M2,localExcessWm2:100});
  assert.equal(full.maxReleaseWm2,100);near(full.reservoirJm2*MARS_AREA_M2,1e12,.001);
  const small=scalePatchToPlanet({reservoirJ:1e12,heatedAreaM2:1e8,localExcessWm2:100});
  near(small.maxReleaseWm2,1e10/MARS_AREA_M2);assert(small.maxReleaseWm2<.00007);
  assert.equal(scalePatchToPlanet({reservoirJ:1e12,heatedAreaM2:0, localExcessWm2:100}).maxReleaseWm2,0);
  const cfg={...p,maxReleaseWm2:0}; const s={surfaceK:250,reservoirJm2:0};
  const cool = n=>{let v=s;for(let i=0;i<n;i++)v=stepEnergyScenario(v,cfg,earthDay/n).state;return v.surfaceK;};
  assert(Math.abs(cool(24)-cool(960)) < Math.abs(cool(1)-cool(960)));
  const slow=stepEnergyScenario(s,{...cfg, areaHeatCapacityJm2K:p.areaHeatCapacityJm2K*4},earthDay).state;
  assert(slow.surfaceK>cool(1)&&slow.surfaceK<250);
});
test('fixed-seed varied scenarios conserve in SI; step stays between initial and instantaneous equilibria',()=>{
  let seed=4444; const u=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/4294967296);
  for(let i=0;i<600;i++){
    const cfg={irradianceWm2:u()*1200,bondAlbedo:u(),irAbsorptivity:u(),areaHeatCapacityJm2K:1e4+1e6*u(),maxReleaseWm2:u()*20};
    const s={surfaceK:50+u()*400,reservoirJm2:u()*1e8}, dt=10+365*earthDay*u();
    const r=stepEnergyScenario(s,cfg,dt),l=r.ledger;
    const eq=((r.flux.globalMeanAbsorbedWm2+r.flux.geologicalTransferWm2)/(SIGMA*(1-cfg.irAbsorptivity*.5)))**.25;
    assert(r.state.surfaceK>=Math.min(s.surfaceK,eq)-1e-9&&r.state.surfaceK<=Math.max(s.surfaceK,eq)+1e-9);
    assert(l.internalTransferJm2>=0&&l.internalTransferJm2<=cfg.maxReleaseWm2*dt);
    assert.equal(l.internalTransferJm2,s.reservoirJm2-r.state.reservoirJm2);
    near(l.closureJm2,0,1e-12*Math.max(l.absorbedJm2,l.emittedJm2,1)+2e-6);
  }
});
test('upper bound only for energy actually delivered to liquid-permitted ice; never claim water or life',()=>{
  const h={availableAtIceJm2:1e6,iceKgM2:8,iceK:253.15,meltK:273.15,specificHeatIceJkgK:2000,latentFusionJkg:334000,liquidPermitted:true};
  near(iceMeltCeiling(h).upperBoundKgM2,1e6/374000);
  near(iceMeltCeiling({...h,iceKgM2:.2}).upperBoundKgM2,.2);
  for(const missing of [{liquidPermitted:null},{liquidPermitted:false},{availableAtIceJm2:null}]){
    assert.equal(iceMeltCeiling({...h,...missing}).upperBoundKgM2,null);
  }
  for(const none of [{availableAtIceJm2:0},{iceKgM2:0}]){
    assert.equal(iceMeltCeiling({...h,...none}).upperBoundKgM2,0);
  }
});
test('reject invalid SI quantities rather than replace them with plausible defaults',()=>{
  const s={surfaceK:200,reservoirJm2:100};
  for(const patch of [{bondAlbedo:1.1},{irAbsorptivity:-.1},{irradianceWm2:-1},{maxReleaseWm2:Infinity},{areaHeatCapacityJm2K:0}])
    assert.throws(()=>stepEnergyScenario(s,{...p,...patch},1));
  assert.throws(()=>stepEnergyScenario({...s,surfaceK:-1},p,1));
  assert.throws(()=>stepEnergyScenario({...s,reservoirJm2:-1},p,1));
  assert.throws(()=>stepEnergyScenario(s,p,-1)); assert.throws(()=>solarAtDistanceRatio(0));
  assert.throws(()=>scalePatchToPlanet({reservoirJ:0,heatedAreaM2:MARS_AREA_M2*2,localExcessWm2:1}));
});
