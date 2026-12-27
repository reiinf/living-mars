import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';
import {curves,requiredWt,depression,solution,saturationMK,headTest,splitSurface,filmConcentration,coldSolidEndpoint,materialEnvelopes} from './chemistry.mjs';
import {run} from './study.mjs';
const near=(x,y,e)=>assert(Math.abs(x-y)<=e,x+' != '+y);
test('Bodnar table 1 rounded reference points; inverse monotone including endpoints; no extrapolation',()=>{
 for(const [delta,pct] of [[1,1.74],[4,6.45],[5,7.86],[10,13.94],[15,18.63],[20,22.38],[21,23.05]])near(100*requiredWt(delta),pct,.006);
 for(const c of Object.values(curves)){let old=-1;for(let i=0;i<=105;i++){const d=c.maxDep*(i/105),w=requiredWt(d,c);near(depression(w,c),d,1e-10);assert(w>old);old=w;}assert.throws(()=>requiredWt(c.maxDep+.001,c));}
 assert.throws(()=>requiredWt(-1));assert.throws(()=>depression(NaN,curves.Bodnar));
});
test('estimates vapour pressure from water partial pressure rather than total air and separates boiling',()=>{
 const s=saturationMK(273.16);near(s.icePa,611.657,.01);near(s.liquidPa,611.657,.01);near(s.iceCoexistenceAw,1,.00001);
 const e=headTest(-8.67117099,.916798,2.5501467,114.79745);near(e.eqMbar,2.915236,.00001);assert.equal(e.tendency,'evaporation');assert(!e.boilingFavoured);
 assert.equal(headTest(-8.67117099,.916798,4,114.79745).tendency,'condensation');assert(headTest(-8.67117099,.916798,1,1.1).boilingFavoured);
 assert.throws(()=>headTest(-10,.85,5,4));assert.throws(()=>saturationMK(160));
});
test('finite well-mixed withdrawal permits only dissolved salt on surface; pure water loss concentrates without exporting solute',()=>{
 const split=splitSurface(2.26645565652,2.2,.24);near(split.openSaltKg,.007037136385,2e-12);near(split.poreSaltKg+split.openSaltKg,.24,1e-14);
 for(const mode of ['freeze','evaporate']){
  const x=filmConcentration(split.openWaterKg,split.openSaltKg,split.openWaterKg/2,mode);near(x.remainingWaterKg+x.transferredToIceKg+x.transferredToVaporKg,split.openWaterKg,1e-14);near(x.dissolvedWtIfOnIceBranch,.1747707082,1e-9);assert.equal(x.soluteExportKg,0);assert.equal(x.retainedSaltKg,split.openSaltKg);assert.equal(x.latentHeatIntoFilmJ>0,mode==='evaporate');}
 assert.equal(filmConcentration(.066,.007,.06,'evaporate').dissolvedWtIfOnIceBranch,null);assert.equal(filmConcentration(.066,.007,.066,'evaporate').dissolvedWtIfOnIceBranch,null);
 assert.equal(splitSurface(1,2.2,.2).openSaltKg,0);assert.throws(()=>splitSurface(0,0,.2));assert.throws(()=>filmConcentration(.01,0,.05,'freeze'));
});
test('hydrohalite cannot create either water or salt; very dry and salt-free controls',()=>{
 for(const [w,s] of [[24,.24],[.005,.24],[0,.24],[24,0]]){const x=coldSolidEndpoint(w,s);near(x.unboundH2O+x.boundH2O,w,1e-14);near(x.unhydratedNaCl+x.hydrateNaCl,s,1e-14);near(x.boundH2O,x.hydrateNaCl*2*.01801528/.05844277,1e-14);}
});
test('finite hypothetical perchlorate and N stocks: counterions balanced, nitrate not elemental N, actual chemistry null',()=>{
 const m=materialEnvelopes();for(const p of [...m.phoenixMg,...m.phoenixCa]){near(p.cationMol*2,p.anionMol,1e-14);near(p.drySaltEquivalentKg,p.cationKg+p.perchlorateAnionKg,1e-14);}
 near(m.phoenixMg[0].eutecticWaterUpperKg,.005713028359,1e-12);near(m.phoenixMg[1].eutecticWaterUpperKg,.008569542538,1e-12);assert.equal(m.phoenixCa[0].eutecticWaterUpperKg,null);
 near(m.galeTotalNequivalentKg.Rocknest[0],.00002484952584,2e-14);assert.equal(m.hellasNDeliverableKg,null);assert.equal(m.hellasPDeliverableKg,null);assert.equal(m.chemicalWorkJ,null);assert.equal(materialEnvelopes(0).phoenixMg[0].eutecticWaterUpperKg,0);
});
test('365-day genesis replay closes every regional water/salt/heat budget and reproduces published V6 floating point',()=>{
 const r=run();assert.deepEqual(r,JSON.parse(fs.readFileSync(new URL('./results.json',import.meta.url))));
 assert(r.controls.maxStockDiffKg<1e-11&&r.controls.maxTemperatureDiffK<1e-11);assert(r.closure.waterKg<1e-10&&r.closure.saltKg<1e-12&&r.closure.perStepHeatMJ<1e-11&&r.closure.cumulativeHeatMJ<1e-10&&r.closure.chargeMol===0);
 for(const [k,d] of Object.entries({V6:65,Bodnar:70,BodnarMatched:70,BodnarHalf:93,BodnarSealed:102}))assert.equal(r.events.hellas[k].oneMgOutside.fullFrame,d);
 for(const [k,d] of Object.entries({V6:68,Bodnar:75,BodnarMatched:75}))assert.equal(r.events.hellas[k].twoAndHalfPercent.fullFrame,d);
 assert.equal(r.events.valles.V6.oneMgOutside.fullFrame,67);assert.equal(r.events.valles.Bodnar.oneMgOutside.fullFrame,89);
 assert.equal(r.events.olympus.Bodnar.oneMgLiquid.fullFrame,146);assert.equal(r.events.olympus.BodnarMatched.oneMgLiquid.fullFrame,179);assert(!r.events.olympus.Bodnar.oneMgOutside);
 const c=r.hellasSelected.Bodnar.find(x=>x.day===65);near(c.liquid,1.703164636,2e-9);assert.equal(c.open,0);near(r.head65.maxLiquidWaterAtV6Temp,1.683928902,2e-9);
 const short=run(64);assert(!short.events.hellas.V6.oneMgOutside&&!short.events.hellas.Bodnar.oneMgOutside);assert.equal(short.head65,null);
});
