// Independent acceptance tests at the public API boundary; no internal tick access.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createWorld,DAY,SITES} from '../src/world.js';
import {ATMOSPHERE_SPECIES,ATMOSPHERE_PARAMETERS} from '../src/atmosphere.js';
import {solarAt} from '../src/solar.js';
const source=JSON.parse(fs.readFileSync(new URL('./pre-energy-world.json',import.meta.url)));
const archived=JSON.parse(fs.readFileSync(new URL('./pre-merged-v5-world.json',import.meta.url)));
const current={...source,chapters:source.chapters.slice(0,2)};
const unified=JSON.parse(fs.readFileSync(new URL('../docs/research/Q-08/v6-world.json',import.meta.url)));
const currentVII=JSON.parse(fs.readFileSync(new URL('../docs/research/frozen-v7/data/world.json',import.meta.url)));
const canonicalVIII=JSON.parse(fs.readFileSync(new URL('../docs/research/frozen-v8/data/world.json',import.meta.url)));
const keys=Object.keys(ATMOSPHERE_SPECIES),reservoirs=['air','deep','bound','escaped'];
const sum=xs=>xs.reduce((a,b)=>a+b,0),total=(r)=>sum(Object.values(r));
const near=(a,b,tol=1e-8)=>assert(Math.abs(a-b)<=tol,`expected ${a} ≈ ${b} ±${tol}`);
const at=(w,day)=>w.sample(w.epoch+day*DAY);
const everyStore=(s,fn)=>reservoirs.forEach(r=>keys.forEach(k=>fn(r,k,s.atmosphere.state[r][k])));
const speciesMass=(s,k)=>sum(reservoirs.map(r=>s.atmosphere.state[r][k]));

// Test both rollout schedules. The latter is a frozen previous-version forecast, NOT
// historical observations the public timeline is allowed to expose before they occur.
for(const [spec,startDay,name] of [[current,1,'frozen day1'],[archived,4,'frozen staggered'],[unified,0,'archived VI genesis'],[currentVII,0,'archived VII genesis'],[canonicalVIII,0,'canonical VIII genesis']]){
test(name+': dry atmospheric mass, mole fractions and pressure stay mutually consistent, including archive fractions',()=>{
 const w=createWorld(spec),start=at(w,startDay),chronological=createWorld(spec),baseline=keys.map(k=>speciesMass(start,k));
 assert.equal(start.atmosphere.fromDay,startDay);
 assert.equal(start.hydrology.fromDay,startDay===4?3:startDay);
 const order=[36525,startDay,startDay+.01,5000.24,14.125,7.99,365.5,105.3,startDay,6000,36525];
 const byDay=new Map([...new Set(order)].sort((a,b)=>a-b).map(d=>[d,at(chronological,d)]));
 for(const day of order){const s=at(w,day),a=s.atmosphere,d=a.diagnostics;
  assert.deepEqual(s,byDay.get(day),'sampling order changed the observable world');
  const pressure=total(a.state.air),moles=sum(keys.map(k=>a.state.air[k]/ATMOSPHERE_SPECIES[k].molarMass));
  assert(!('h2o' in a.state.air),'three finite local water columns are not a planet-wide source');
  near(s.pressure,pressure);near(d.pressureMbar,pressure);near(d.meanMolarMass,pressure/moles);
  near(sum(keys.map(k=>d.species[k].moleFraction)),1);near(sum(keys.map(k=>d.species[k].partialMbar)),pressure);
  everyStore(s,(r,k,v)=>assert(Number.isFinite(v)&&v>=0,`${day}/${r}/${k}: invalid conserved store ${v}`));
  keys.forEach((k,i)=>{const x=d.species[k],weight=a.state.air[k],fraction=weight/ATMOSPHERE_SPECIES[k].molarMass/moles;
   near(speciesMass(s,k),baseline[i]);near(x.weightMbarEq,weight);near(x.kgM2,weight*100/3.71);
   near(x.moleFraction,fraction);near(x.partialMbar,pressure*fraction);
  });
  near(s.oxygenMbar,d.species.o2.partialMbar);near(s.oxygenPct,100*d.species.o2.moleFraction);
  reservoirs.forEach(r=>near(d.totals[r],total(a.state[r])));near(d.totals.total,sum(baseline));
  near(s.geology.gas,d.totals.deep);assert(s.geology.gas<=s.geology.initialGas&&s.geology.heat<=s.geology.initialHeat);
  assert(a.state.bound.o2<=ATMOSPHERE_PARAMETERS.oxygenBindingCapacityMbarEq+1e-12);
  assert(s.notes.every(n=>n.day<=Math.floor(day)));assert.equal(s.living,0);assert.equal(s.daily.oxygenSource,0);
 }
});

test(name+': every atmospheric daily transfer closes its own stocks; no direct abiotic oxygen source or phantom H₂O',()=>{
 const w=createWorld(spec);let a=at(w,startDay),escaping=0,degassing=0,binding=0;
 const waterMass0=a.hydrology.sites.map(h=>h.ice+h.liquid+h.vapor);
 for(let day=startDay;day<1500;day++){
  let b=at(w,day+1),mid=at(w,day+.37);const {state,flows}=a.atmosphere,closing=b.atmosphere.state;
  for(const k of keys){const released=flows.degassed[k],lost=flows.escaped[k],bound=flows.bound[k];
   assert([released,lost,bound].every(x=>Number.isFinite(x)&&x>=0));assert(released<=state.deep[k]+1e-10);
   near(closing.deep[k],state.deep[k]-released);near(closing.air[k],state.air[k]+released-lost-bound);
   near(closing.bound[k],state.bound[k]+bound);near(closing.escaped[k],state.escaped[k]+lost);
   if(k==='o2')assert.equal(released,0,'scenario has no deep oxygen source');
   if(k!=='o2')assert.equal(bound,0,'no unsupported chemical storage reaction');
   reservoirs.forEach(r=>near(mid.atmosphere.state[r][k],state[r][k]+.37*(closing[r][k]-state[r][k])));
  }
  const added=total(flows.degassed),lost=total(flows.escaped),bound=total(flows.bound),daily=a.daily;
  near(b.pressure-a.pressure,added-lost-bound);near(daily.pressure,added-lost-bound);
  near(daily.temperature,daily.heat+daily.greenhouse+daily.cooling);near(b.temp-a.temp,daily.temperature);
  near(daily.heat,a.geology.heat-b.geology.heat);
  // CO₂-specific greenhouse proxy: adding inert gas is not itself CO₂ warming.
  const p=b.atmosphere.diagnostics.species.co2.partialMbar, p0=6.36*.955;
  const qc=Math.max(6,Math.min(100,p)),ref=q=>(586.2*.75/4 * (1+.75*.004*(100*q)**.4551)/5.670374419e-8)**.25;
  const eq=spec===canonicalVIII?ref(qc)-ref(p0)+.017*(p-qc):.017*(p-p0);
  near(daily.greenhouse,eq*.012*daily.weather);
  near(b.oxygenMbar-a.oxygenMbar,daily.oxygenSource+daily.oxygenMixingDelta-daily.oxygenSink);
  assert(b.hydrology.sites.every(h=>h.readiness.ready===null&&!h.readiness.replicatorObserved&&!h.readiness.seedEnabled));
  b.hydrology.sites.forEach((h,i)=>near(h.ice+h.liquid+h.vapor,waterMass0[i]));
  escaping+=lost;degassing+=added;binding+=bound;a=b;
 }
 assert(escaping>0&&degassing>0&&binding>0,'active transfer paths must actually be exercised');
});

test(name+': local chemical diagnosis uses the same water and dry-gas stocks and does not invent life or usable energy',()=>{
 const w=createWorld(spec);let dry=0,wet=0,lit=0,dark=0;
 for(let day=startDay;day<=200;day++)for(const f of [0,.001,.27,.68,.999]){
  const s=at(w,day+f),sun=solarAt(w.epoch,w.epoch+(day+f)*DAY);
  s.geochemistry.sites.forEach((g,i)=>{const h=s.hydrology.sites[i],x=h.diagnostics;
   assert.equal(g.siteId,SITES[i].id);near(g.liquidKgM2,h.liquid);near(g.dissolvedSaltKgM2,x.saltDissolved);
   near(g.dissolvedSaltKgM2+g.undissolvedSaltKgM2,x.saltTotal);near(g.dissolvedSaltMolM2,g.dissolvedSaltKgM2/.05844);
   assert.equal(g.waterActivity,x.waterActivity);
   if(h.liquid===0){dry++;assert.equal(g.dissolvedSaltKgM2,0);assert.equal(g.saltMassFraction,null);assert.equal(g.saltMolKgWater,null);assert.equal(g.liquidState,'absent');}
   else{wet++;near(g.saltMassFraction,g.dissolvedSaltKgM2/(h.liquid+g.dissolvedSaltKgM2));near(g.saltMolKgWater,g.dissolvedSaltKgM2/.05844/h.liquid);}
   assert.equal(g.pH,null);
   near(g.localPressureMbar,x.localPressureMbar);near(g.gasPartialsMbar.h2o,x.vaporPartialMbar);
   near(g.gasDryPressureMbar+g.gasPartialsMbar.h2o,g.localPressureMbar);
   near(total(g.gasPartialsMbar)+g.gasUnspecifiedMbar,g.localPressureMbar);
   for(const k of keys)near(g.gasPartialsMbar[k],s.atmosphere.diagnostics.species[k].moleFraction*g.gasDryPressureMbar);
   near(g.oxygenPartialMbar,g.gasPartialsMbar.o2);
   for(const [k,p] of Object.entries(g.gasPartialsMbar))near(g.gasMolesPerM3[k],100*p/(8.31446261815324*(x.localTempC+273.15)));
   const rad=x=>Math.PI*x/180,lat=rad(SITES[i].lat),solLat=rad(sun.lat);
   const incidence=Math.max(0,Math.sin(lat)*Math.sin(solLat)+Math.cos(lat)*Math.cos(solLat)*Math.cos(rad(SITES[i].lon-sun.lon)));
   near(g.photons.upperWm2,586.2*incidence,1e-6);if(incidence>1e-6)lit++;else dark++;
   for(const key of ['surfaceWm2','poreWm2','usableWm2'])assert.equal(g.photons[key],null);
   for(const k of ['C','H','N','O','P','S','Fe']){assert.equal(g.elements[k].status,'unknown');assert.equal(g.elements[k].availableMolM2,null);}
   for(const key of ['redoxAvailable','redoxEnergyJm2','ready'])assert.equal(g[key],null);
   assert.equal(g.replicatorObserved,false);assert.equal(g.seedEnabled,false);
  });
 }
 assert(dry>0&&wet>0&&lit>0&&dark>0,'dry, wet, daylit and dark local chemistry must all be exercised');
});
}
