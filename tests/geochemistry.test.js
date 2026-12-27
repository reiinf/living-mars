import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {diagnoseGeochemistry,incidentSolarPotential,MEAN_MARS_SOLAR_WM2,MOLAR_NACL_KG} from '../src/geochemistry.js';
import {initialHydrology,diagnoseHydrology,stepHydrology} from '../src/hydrology.js';
import {createWorld,DAY,SITES} from '../src/world.js';
import {solarAt} from '../src/solar.js';

const close=(a,b,tol=1e-10)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,`${a} vs ${b}`);
const P_REF=10,PARTS=Object.freeze({co2:9.5,n2:.27,ar:.16,o2:.015,co:.007,other:.048});
const loc=(state,temp=-10,pressure=25,overrides)=>{
  const d=diagnoseHydrology(state,{siteId:'valles',localTempC:temp,pressureMbar:pressure},overrides);
  return {...state,diagnostics:{...d,localTempC:temp}};
};
const args=(column,sun={lat:0,lon:0},atmosphericPartialsMbar=PARTS)=>({
  column,siteId:'valles',lat:0,lon:0,sun,atmosphericPartialsMbar,atmospherePressureMbar:P_REF
});
const checkUnknown=g=>{
 for(const x of Object.values(g.elements)){
  assert.equal(x.availableMolM2,null);assert.equal(x.status,'unknown');
 }
 assert.deepEqual(Object.keys(g.elements),['C','H','N','O','P','S','Fe']);
 for(const k of ['pH','redoxAvailable','redoxEnergyJm2','ready'])assert.equal(g[k],null);
 assert.equal(g.seedEnabled,false);assert.equal(g.replicatorObserved,false);
 assert.equal(g.photons.surfaceWm2,null);assert.equal(g.photons.poreWm2,null);assert.equal(g.photons.usableWm2,null);
};

test('a dry column reports zero dissolved analogue stock but unknown molality, phase concentration and pH',()=>{
 const h=loc(initialHydrology('valles')),before=structuredClone(h);
 const input=args(h);Object.freeze(h.diagnostics);Object.freeze(h);Object.freeze(input);
 const g=diagnoseGeochemistry(input);
 assert.deepEqual(h,before);assert.equal(g.siteId,'valles');
 assert.equal(g.liquidKgM2,0);assert.equal(g.waterActivity,null);
 assert.equal(g.dissolvedSaltKgM2,0);assert.equal(g.dissolvedSaltMolM2,0);
 close(g.undissolvedSaltKgM2,g.saltTotalKgM2);
 assert.equal(g.saltMolKgWater,null);assert.equal(g.saltMassFraction,null);assert.equal(g.liquidState,'absent');
 assert.ok(g.photons.upperWm2>0);checkUnknown(g);
 g.elements.N.gasSpecies.push('invented');assert.deepEqual(diagnoseGeochemistry(input).elements.N.gasSpecies,['n2']);
});

test('solution follows exact inherited finite stock, kg solution vs mol per kg water never confused',()=>{
 for(const liquid of [1e-12,.01,.4,3]){
  const h=loc({ice:8-liquid,liquid,vapor:0,groundTempC:-10});
  const g=diagnoseGeochemistry(args(h));
  close(g.dissolvedSaltKgM2,h.diagnostics.saltDissolved);
  close(g.undissolvedSaltKgM2+g.dissolvedSaltKgM2,g.saltTotalKgM2);
  close(g.saltMassFraction,g.dissolvedSaltKgM2/(liquid+g.dissolvedSaltKgM2));
  close(g.saltMolKgWater*MOLAR_NACL_KG*liquid,g.dissolvedSaltKgM2);
  close(g.dissolvedSaltMolM2*MOLAR_NACL_KG,g.dissolvedSaltKgM2);
  assert.equal(g.waterActivity,h.diagnostics.waterActivity);
  assert.equal(g.liquidState,h.diagnostics.bulkCanRetainLiquid?'can-retain':'not-equilibrium');
  assert(g.saltMassFraction<=.233+1e-14);
  checkUnknown(g);
 }
 const pure=diagnoseGeochemistry(args(loc({ice:1,liquid:1,vapor:0,groundTempC:1},2,25,{saltKgM2:0})));
 close(pure.saltMolKgWater,0);close(pure.saltMassFraction,0);close(pure.waterActivity,1);
});

test('local water vapour takes its share of total pressure, dry gases fill remaining pressure only',()=>{
 const h=loc({ice:7.7,liquid:.1,vapor:.2,groundTempC:-10});
 const g=diagnoseGeochemistry(args(h));
 const pV=h.diagnostics.vaporPartialMbar,local=h.diagnostics.localPressureMbar,dry=local-pV;
 close(g.gasPartialsMbar.h2o,pV);close(g.gasDryPressureMbar,dry);
 close(g.gasUnspecifiedMbar,0);
 close(Object.values(g.gasPartialsMbar).reduce((a,p)=>a+p,0)+g.gasUnspecifiedMbar,local);
 for(const [key,p] of Object.entries(PARTS))close(g.gasPartialsMbar[key],p/P_REF*dry);
 for(const [key,p] of Object.entries(g.gasPartialsMbar))close(g.gasMolesPerM3[key]*8.31446261815324*(h.diagnostics.localTempC+273.15)/100,p);
 close(g.oxygenPartialMbar,PARTS.o2/P_REF*dry);
 assert(g.oxygenPartialMbar<PARTS.o2/P_REF*local);
 assert.deepEqual(g.elements.C.gasSpecies,['co2','co']);
 assert.deepEqual(g.elements.N.gasSpecies,['n2']);assert.deepEqual(g.elements.H.gasSpecies,['h2o']);
 assert.deepEqual(g.elements.Fe.gasSpecies,[]);checkUnknown(g);
});

test('unresolved atmosphere does not create missing species or pressure: explicit remainder and null oxygen',()=>{
 const h=loc(initialHydrology('valles'));
 const g=diagnoseGeochemistry(args(h,undefined,{co2:6,n2:.5}));
 assert.equal(g.oxygenPartialMbar,null);
 assert.equal(g.gasMolesPerM3.o2,undefined);
 close(g.gasUnspecifiedMbar,25*3.5/10);
 close(Object.values(g.gasPartialsMbar).reduce((a,p)=>a+p,0)+g.gasUnspecifiedMbar,g.localPressureMbar);
 assert.deepEqual(g.elements.C.gasSpecies,['co2']);
 checkUnknown(g);
});

test('solar potential depends on true geographic solar angle, no power assigned to brine or atmosphere',()=>{
 const noon=incidentSolarPotential(0,0,{lat:0,lon:0}), dusk=incidentSolarPotential(0,90,{lat:0,lon:0});
 close(noon.upperWm2,MEAN_MARS_SOLAR_WM2);close(dusk.upperWm2,0,1e-10);
 close(incidentSolarPotential(0,60,{lat:0,lon:0}).upperWm2,MEAN_MARS_SOLAR_WM2*.5);
 assert.equal(incidentSolarPotential(0,180,{lat:0,lon:0}).upperWm2,0);
 close(incidentSolarPotential(20,-179,{lat:20,lon:181}).upperWm2,MEAN_MARS_SOLAR_WM2);
 const h=loc(initialHydrology('valles')),light=diagnoseGeochemistry(args(h)),night=diagnoseGeochemistry(args(h,{lat:0,lon:180}));
 assert.equal(night.photons.upperWm2,0);assert.ok(light.photons.upperWm2>0);
 const {photons:discardLight,...a}=light,{photons:discardNight,...b}=night;assert.deepEqual(a,b);
 checkUnknown(light);checkUnknown(night);
});

test('phase changes and temperature over years never create chemistry inventory or eligibility',()=>{
 let h=initialHydrology('valles');
 for(let i=0;i<2000;i++){
  const temp=-22+37*Math.sin(i/50),pressure=2+40*Math.pow(Math.sin(i/170),2);
  const x=stepHydrology(h,{siteId:'valles',localTempC:temp,pressureMbar:pressure});
  h=x.state;const g=diagnoseGeochemistry(args({...h,diagnostics:{...x.diagnostics,localTempC:temp}}));
  close(g.undissolvedSaltKgM2+g.dissolvedSaltKgM2,g.saltTotalKgM2);
  close(Object.values(g.gasPartialsMbar).reduce((sum,p)=>sum+p,0)+g.gasUnspecifiedMbar,pressure);
  if(!h.liquid){assert.equal(g.saltMolKgWater,null);assert.equal(g.saltMassFraction,null);}
  checkUnknown(g);
 }
});

test('reject inconsistent supplied chemistry, excess atmospheric pressure, impossible T and invalid geometry',()=>{
 const h=loc(initialHydrology('valles'));
 assert.throws(()=>diagnoseGeochemistry(args(h,undefined,{co2:11})),/Парциальные/);
 assert.throws(()=>diagnoseGeochemistry(args(h,undefined,{co2:-1})),/состав/);
 assert.throws(()=>diagnoseGeochemistry(args(h,undefined,{h2o:1})),/состав/);
 assert.throws(()=>diagnoseGeochemistry(args({...h,diagnostics:{...h.diagnostics,saltDissolved:.1}})),/баланс раствора/);
 assert.throws(()=>diagnoseGeochemistry(args({...h,diagnostics:{...h.diagnostics,localTempC:-274}})),/давление или температура/);
 assert.throws(()=>diagnoseGeochemistry(args({...h,diagnostics:{...h.diagnostics,vaporPartialMbar:26}})),/давление/);
 assert.throws(()=>incidentSolarPotential(91,0,{lat:0,lon:0}),/солнечная геометрия/);
});

test('public world uses one selected moment and preserves pre-V archives',()=>{
 const spec=JSON.parse(fs.readFileSync(new URL('./pre-energy-world.json',import.meta.url)));
 const from=spec.chapters.find(c=>c.engine==='climate-v5').fromDay,w=createWorld(spec);
 assert.equal(w.sample(w.epoch+from*DAY-1).geochemistry,undefined);
 const frames=[from,from+.5,from+1.25,44.1,100.9,250.7,1000,36525];
 for(const d of frames){
  const ms=w.epoch+d*DAY,s=w.sample(ms),sun=solarAt(w.epoch,w.epoch+s.age*DAY);
  for(const [i,g] of s.geochemistry.sites.entries()){
   const h=s.hydrology.sites[i],site=SITES[i];
   close(g.liquidKgM2,h.liquid);
   close(g.dissolvedSaltKgM2,h.diagnostics.saltDissolved);
   close(g.gasPartialsMbar.h2o,h.diagnostics.vaporPartialMbar);
   close(Object.values(g.gasPartialsMbar).reduce((a,p)=>a+p,0)+g.gasUnspecifiedMbar,h.diagnostics.localPressureMbar);
   close(g.photons.upperWm2,incidentSolarPotential(site.lat,site.lon,sun).upperWm2);
   checkUnknown(g);assert.equal(s.sites[i].life,0);
  }
  assert.equal(s.daily.oxygenSource,0);
 }
});
