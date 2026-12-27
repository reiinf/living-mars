import test from 'node:test';
import assert from 'node:assert/strict';
import {AREA,YEAR,makePair,waterMass,mixVapor,absorbedAnomaly,boundaryShift,validate} from '../../../../src/cycles/water.js';
import {canonicalForcing,runBranch,previewAt} from './run.mjs';
const stock=(ice=0,vapor=0)=>({ice,liquid:0,vapor,groundTempC:-50});
const near=(x,y,n=1e-10)=>assert.ok(Math.abs(x-y)<=n,`${x} differs from ${y} by > ${n}`);
const kg=x=>x.ice+x.liquid+x.vapor;
test('one pair, one square metre (no duplicated water), immutable initial state',()=>{
  const s=stock(8,.1),p=makePair(s);
  near(waterMass(p),8.1);assert.notEqual(p[0],p[1]);p[0].ice=6;assert.equal(s.ice,8);
});
test('equal dry parcels: equal mixing ratio means zero net flux, no wind means no flux',()=>{
  const c=[stock(8,.8),stock(1,.8)];near(mixVapor(c,24,1),0);
  c[0].vapor=1;near(mixVapor(c,24,Infinity),0);assert.equal(c[0].vapor,1);
});
test('air concentration difference decays with specified time constant, never overshoots',()=>{
  for(const tau of [1e-9,.01,1,1e3,1e9]){
    const c=[stock(8,1),stock(1,.1)],m=waterMass(c);
    const moved=mixVapor(c,4,tau);near(c[0].vapor-c[1].vapor,.9*Math.exp(-4/tau));
    near(moved,AREA*(1-c[0].vapor));near(waterMass(c),m);
    assert.ok(c[0].vapor>=.1&&c[1].vapor>=.1&&moved>=0);
    const a=structuredClone(c),b=structuredClone(c);
    mixVapor(a,2,tau);mixVapor(a,19,tau);mixVapor(b,21,tau);near(a[0].vapor,b[0].vapor);
  }
});
test('sun seen by opposing facets: flat zero, either direction possible, yearly repeat',()=>{
  const o=validate({tiltDeg:30});
  const z=absorbedAnomaly(0,0,validate({}));assert.deepEqual(z,[0,0]);
  const a=absorbedAnomaly(0,80,o),b=absorbedAnomaly(0,80+YEAR/2,o);
  assert.ok(a[0]>a[1]&&b[0]<b[1]);near(a[0],b[1]);near(a[1],b[0]);
  near(a[0],absorbedAnomaly(0,80+YEAR,o)[0]);
  const noSun=absorbedAnomaly(0,80,validate({tiltDeg:30,transmission:0}));
  assert.ok(noSun.every(x=>x===0));
});
test('radiative boundary correction solves differential heat balance rather than adding absolute sunlight',()=>{
  for(const t of [-90,-50,-5])for(const w of [-40,0,50,100]){
    const d=boundaryShift(t,w,1.5,.97),k=t+273.15;
    near(1.5*d+.97*5.670374419e-8*((k+d)**4-k**4),w,1e-10);
  }
});
test('invalid configurations fail rather than converting missing data to a default stock',()=>{
  assert.throws(()=>validate({northVisible:1.3}));assert.throws(()=>validate({exchangeHours:-1}));
  assert.throws(()=>makePair(stock(-1,0)));assert.throws(()=>mixVapor([stock(),stock()],-1,2));
  assert.throws(()=>canonicalForcing(36526));
});
const rows=canonicalForcing(3*YEAR);
test('end-to-end control replays local V6 exactly with identical flat parcels; wind alone cannot change it',()=>{
  const a=runBranch(rows,{}),b=runBranch(rows,{exchangeHours:6});
  for(const [id,day] of [['hellas',44],['valles',47],['olympus',179]]){
    for (const q of [a[id],b[id]]){
      near(q.maxDifferenceFromV6.kgM2,0,1e-11);near(q.maxDifferenceFromV6.degC,0,1e-11);
      assert.deepEqual(q.firstLiquidEndDay,[day,day]);
      assert.equal(q.lifetime.northToSouth+q.lifetime.southToNorth,0);
    }
  }
});
test('when warming and when cooling: mass, signed heat ledgers, finite stocks; accumulation != gross flow',()=>{
  const a=runBranch(rows,{tiltDeg:30,exchangeHours:6});
  for(const p of Object.values(a)){
    assert.ok(p.maxCumulativeMassErrorKg<1e-9);assert.ok(p.maxCumulativeEnergyErrorMJ<1e-8);
    assert.ok(p.maxEnergyStepMJ<1e-10&&p.maxEnergySplitMJ<1e-10);
    const f=p.lifetime;
    near(f.latentNorthToSouthMJ,2.834*(f.northToSouth-f.southToNorth));
    near(f.boundaryHeatMJ,f.referenceHeatMJ+f.exposureHeatMJ,1e-9);
    near(kg(p.final[1])-kg(p.history[0][1]),f.northToSouth-f.southToNorth);
    for(const h of Object.values(p.history))for(const x of h)assert.ok(x.ice>=0&&x.liquid>=0&&x.vapor>=0);
  }
  assert.ok(a.valles.annual[3].flux.northToSouth>a.valles.annual[3].flux.southToNorth);
  assert.ok(a.valles.annual[3].flux.southToNorth>0);
});
test('cold-trap sign is not hard-coded: geometry/shadow can reverse it in Olympus analogue',()=>{
  const a=runBranch(rows,{tiltDeg:30,exchangeHours:6}).olympus;
  const b=runBranch(rows,{tiltDeg:30,southVisible:.2,exchangeHours:6}).olympus;
  assert.ok(kg(a.final[0])>kg(a.history[0][0])&&kg(b.final[0])<kg(b.history[0][0]));
});
test('finite scarce source and zero-water case do not create water from wind, dryness, salt or heat',()=>{
  const fixture=rows.slice(0,20).map(day=>day.map(x=>({...x,ice:0,liquid:0,vapor:0})));
  const dry=runBranch(fixture,{tiltDeg:30,exchangeHours:.01});
  for(const x of Object.values(dry)){
    assert.equal(x.lifetime.northToSouth+x.lifetime.southToNorth,0);
    assert.equal(x.lifetime.melt+x.lifetime.deposition+x.lifetime.sublimation,0);
    near(kg(x.final[0])+kg(x.final[1]),0);assert.deepEqual(x.firstLiquidEndDay,[null,null]);
  }
  const scarce=runBranch(rows,{tiltDeg:30,southVisible:.2,exchangeHours:6,northInitialShare:.01});
  for(const x of Object.values(scarce)){
    near(kg(x.history[0][0]),x.initialKg*.01);
    near(kg(x.final[1])-kg(x.history[0][1]),x.lifetime.northToSouth-x.lifetime.southToNorth);
    assert.ok(x.lifetime.northToSouth-x.lifetime.southToNorth<=x.initialKg*.01+1e-10);
  }
});
test('halving 6h to 3h improves 3-MY net stock convergence, not a calendar cutoff',()=>{
  const b=[2,4,8].map(n=>runBranch(rows,{tiltDeg:30,exchangeHours:6},n));
  for(const k of ['hellas','olympus','valles']){
    const m=b.map(x=>kg(x[k].final[0]));
    assert.ok(Math.abs(m[2]-m[1])<Math.abs(m[1]-m[0]));
    near(m[2],m[1],.006);
  }
});
test('diagnostic opens even mid-archive from measured stocks/conditions, without reading a future or mutating V6',()=>{
  const age=44.5,id='hellas',a=previewAt(age,id,{days:30}),b=previewAt(age,id,{days:30});
  assert.deepEqual(a,b);assert.equal(a.archivedAge,age);near(a.startingWaterKg,24,1e-10);
  assert.ok(a.starting[0].liquidKg>0);
  for(const z of ['iceKg','liquidKg','vaporKg','groundTempC'])assert.equal(a.starting[0][z],a.starting[1][z]);
  assert.ok(a.heldLocalPressureMbar>0&&a.heldTempC!==0);
  near(a.withWind.massErrorKg,0);near(a.withoutWind.massErrorKg,0);
  assert.equal(a.withoutWind.toSouthKg+a.withoutWind.toNorthKg,0);assert.ok(a.withWind.toSouthKg>0);
  near(a.withWind.grossTransferredKg,a.withWind.toSouthKg+a.withWind.toNorthKg);
  assert.ok(a.withWind.phaseMaxKgSimultaneous.liquidKg<=a.startingWaterKg);
  for(const days of [1,30,687]){
    const p=previewAt(age,id,{days});
    near(p.withWind.totalClosingKg,p.startingWaterKg);
    for(let i=0;i<2;i++){
      assert.equal(p.withWind.retainedIceKg[i],p.withWind.closing[i].iceKg);
      assert.ok(p.withWind.phaseMaxKgByFacet[i].liquidKg>=p.withWind.closing[i].liquidKg);
    }
  }
  assert.throws(()=>previewAt(44,'other',{}));assert.throws(()=>previewAt(44,id,{days:9000}));
});
test('in a deliberately warm, pressure-starved pure-gas boundary new liquid is NOT owed by heat or elapsed time',()=>{
  const synthetic=p=>Array.from({length:5},()=>rows[0].map(x=>({...x,t:10,p,groundTempC:10})));
  const under=runBranch(synthetic(0),{exchangeHours:6}),above=runBranch(synthetic(150),{exchangeHours:6});
  for(const k of ['hellas','olympus','valles']){
    assert.deepEqual(under[k].firstLiquidEndDay,[null,null]);assert.equal(above[k].firstLiquidEndDay[0],1);
  }
});
