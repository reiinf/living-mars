import {test} from 'node:test';
import assert from 'node:assert/strict';
import {GYPSUM_BENCH as basis, GYPSUM_REFERENCE as R, gypsumReleaseBenchmark as release, gypsumDrivingForce25 as force} from '../src/chemical-availability.js';
const base=Object.freeze({basis,rockKg:1,gypsumMassFraction:.03,exposedFraction:1,initialLiquid25Kg:0,iceAtMeltKg:.1,heatForWaterJ:0});
function close(a,b, abs=1e-12){ assert.ok(Math.abs(a-b) <= abs+1e-12*Math.abs(b), `expected ${a} ≈ ${b}`); }

test('bulk mineral is not free sulfate: no solvent, no contact, no production',()=>{
  const r=release(base); close(r.gypsumKg,.03); close(r.bulkGypsumSulfurKg,.00558653377,1e-10);
  assert.equal(r.releasedUpperMolS,0); assert.equal(r.solventBeforeKg,0); assert.equal(r.solventAfterKg,0);
  assert.equal(r.iceRemainingKg,.1); assert.equal(r.localSulfurMol,null);
  assert.equal(release({...base,exposedFraction:0,initialLiquid25Kg:1}).releasedUpperMolS,0);
  assert.equal(release({...base,gypsumMassFraction:0,initialLiquid25Kg:1}).releasedUpperMolS,0);
});
test('finite heat for liquid and finite ice cannot be spent twice',()=>{
  const r=release({...base,heatForWaterJ:4380}); close(r.iceMeltedAndWarmedKg,.01); close(r.iceRemainingKg,.09);
  close(r.heatSpentJ,4380); close(r.releasedUpperMolS,.0001508819791,1e-12); close(r.releasedUpperKgS*1e6,4.83727625,1e-7);
  const iceLimited=release({...base,heatForWaterJ:100000}); close(iceLimited.iceMeltedAndWarmedKg,.1);
  close(iceLimited.heatSpentJ,43800); close(iceLimited.heatRemainingJ,56200);
  const noIce=release({...base,iceAtMeltKg:0,heatForWaterJ:100000}); assert.equal(noIce.releasedUpperMolS,0); assert.equal(noIce.heatSpentJ,0);
});
test('USGS 15.08 mmol/kg is total in the final solvent after gaining crystal water',()=>{
  const r=release({...base,initialLiquid25Kg:.1}); close(r.releasedUpperMolS/r.solventAfterKg,.01508);
  close(r.releasedUpperKgS*1e6,48.37276249,1e-8); close(r.solventAfterKg,.100054362777);
  close(r.releasedUpperMolCa,r.releasedUpperMolS);
});
test('unexposed mineral cannot dissolve: all transferred ions come from finite solid',()=>{
  const r=release({...base,initialLiquid25Kg:.1,exposedFraction:.001}); close(r.releasedUpperKgS*1e6,5.58653377,1e-8);
  assert.equal(r.exposedGypsumRemainingMol,0); close(r.solidGypsumRemainingMol,r.bulkGypsumMol*.999);
  const all=release({...base,initialLiquid25Kg:20}); assert.equal(all.solidGypsumRemainingMol,0); close(all.releasedUpperKgS,all.bulkGypsumSulfurKg);
  assert.ok(all.releasedUpperMolS/all.solventAfterKg < R.saturatedMolPerKgWater);
});
test('missing, zero and outside-calibration remain distinct; no planet value or rate',()=>{
  for(const key of ['rockKg','gypsumMassFraction','exposedFraction','initialLiquid25Kg','iceAtMeltKg','heatForWaterJ']) {
    const r=release({...base,[key]:null}); assert.equal(r.status,'unknown-inputs'); assert.deepEqual(r.missing,[key]); assert.equal(r.releasedUpperMolS,null);
  }
  for(const r of [release(),release({...base,basis:'cerberus-underground-brine'}),release({...base,temperatureK:208}),release({...base,pressureAtm:.006}),release({...base,initialWaterKind:'brine'}),release({...base,temperatureK:null})]) {assert.equal(r.status,'outside-reference');assert.equal(r.releasedUpperMolS,null);}
  for(const key of ['localSulfurMol','localChemicalEnergyJ','rateMolPerDay']) assert.equal(release(base)[key],null);
  for(const opts of [{exposedFraction:1.2},{gypsumMassFraction:-1},{rockKg:'1'},{iceAtMeltKg:Infinity},{initialLiquid25Kg:NaN},{heatForWaterJ:-1},{rockKg:1e308,gypsumMassFraction:1}]) assert.throws(()=>release({...base,...opts}),RangeError);
});
test('400 finite mass balances preserve S, Ca, bound/free/frozen water and declared heat',()=>{
  for(let i=0;i<400;i++) {
    const input={...base,rockKg:(i+1)/7,gypsumMassFraction:((i*73)%29)/29,exposedFraction:((i*57)%31)/31,
      initialLiquid25Kg:(i%11)*.016,iceAtMeltKg:((i*17)%19)*.023,heatForWaterJ:((i*43)%59)*6500};
    const r=release(input); assert.ok(r.releasedUpperMolS <= r.exposedGypsumMol && r.releasedUpperMolS <= r.solventCeilingMol);
    close(r.solidGypsumRemainingMol+r.releasedUpperMolS,r.bulkGypsumMol);
    close(r.solidGypsumRemainingMol+r.releasedUpperMolCa,r.bulkGypsumMol);
    close(r.iceRemainingKg+r.solventAfterKg+r.solidGypsumRemainingMol*R.crystalWaterKgPerMol,
      input.iceAtMeltKg+input.initialLiquid25Kg+r.bulkGypsumMol*R.crystalWaterKgPerMol);
    close(r.heatRemainingJ+r.heatSpentJ,input.heatForWaterJ,1e-9); close(r.heatSpentJ,r.iceMeltedAndWarmedKg*R.waterPreparationJPerKg,1e-9);
  }
});
test('one decade above or below K reverses the Gibbs sign; no finite chemical work from missing inputs',()=>{
  const k=10**R.log10K25; const f=(factor)=>force({calciumActivity:.01,sulfateActivity:factor*k/.01,waterActivity:1});
  close(f(1).deltaGJPerMol,0,1e-9); close(f(.1).deltaGJPerMol,-5708.0095,0.01); close(f(10).deltaGJPerMol,5708.0095,0.01);
  const water=force({calciumActivity:.01,sulfateActivity:k/.01,waterActivity:.5}); close(water.saturationIndex,2*Math.log10(.5));
  const rounded=force({calciumActivity:.005176,sulfateActivity:.005075,waterActivity:1}); assert.ok(Math.abs(rounded.saturationIndex)<.001);
  assert.equal(force({}).deltaGJPerMol,null); assert.equal(force({calciumActivity:.01,sulfateActivity:0,waterActivity:1}).status,'log-undefined');
  assert.throws(()=>force({calciumActivity:-.01,sulfateActivity:.01,waterActivity:1}),RangeError);
  assert.throws(()=>force({calciumActivity:1,sulfateActivity:1,waterActivity:1.1}),RangeError);
});
