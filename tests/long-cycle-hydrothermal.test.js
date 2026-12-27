import test from 'node:test';
import assert from 'node:assert/strict';
import {createHydrothermal,phaseAt,saturatedVaporKgM3,DAY_S,MY_S} from '../src/long-cycle-hydrothermal.js';
const near=(x,y,tol)=>assert.ok(Math.abs(x-y)<=tol,`${x} ≠ ${y} within ${tol}`);
const run=(o={},days=700,hours=12)=>createHydrothermal(o).advanceTo(days*DAY_S,hours*3600);
function balance(r){near(r.massResidualKg,0,2e-4);near(r.grainResidualKg,0,2e-5);near(r.energyResidualJ,0,500);
  near(r.releasedRockJ+r.unusedRockJ,r.initialRockJ,30);
  near(r.solarAbsorbedJ-r.thermalRadiatedJ,r.boundaryNetJ,3e-9*Math.max(1,r.solarAbsorbedJ));
  for(const p of r.phase){near(p.iceKg+p.liquidKg+p.vaporKg,p.waterKg,1e-6);assert.ok(Math.min(p.iceKg,p.liquidKg,p.vaporKg,p.grainsKg)>=0);
    if(p.liquidKg>0){assert.ok(p.K>=273.16);assert.ok(p.pressurePa>=611.657-1e-7);}}}
test('finite rigid pore: melting costs actual latent heat and satisfies the triple-point screen',()=>{
  const t=273.16,m=2,vol=.1,cap=2e5,v=saturatedVaporKgM3(t)*vol,base=v*(2834000-461.5*t);
  for(const f of [0,.19,.53,1]){const p=phaseAt(m,base+f*(m-v)*334000,cap,vol,0);
    near(p.K,t,1e-10);near(p.liquid,(m-v)*f,1e-12);near(p.ice,(m-v)*(1-f),1e-12);near(p.pressurePa,611.657,1e-7);}
});
test('cold dilute headspace can be entirely vapour; low pressure is not liquid',()=>{
  const m=1e-7,t=220,vol=1,cap=2e5,energy=cap*(t-273.16)+m*(2834000+1850*(t-273.16)-461.5*t);
  const p=phaseAt(m,energy,cap,vol,0);near(p.K,t,1e-10);assert.equal(p.vapor,m);assert.equal(p.ice,0);assert.equal(p.liquid,0);assert.ok(p.pressurePa<611.657);
  for(const bad of [{areaM2:0},{initialWater:[1,2,-1]},{fluxWm2:Infinity},{mode:'random'},{headspaceScale:0}])assert.throws(()=>createHydrothermal(bad),RangeError);
});
test('H0 and dry H2 are two different true negative controls',()=>{
  const sealed=run({mode:'H0'}),dry=run({initialWater:[0,0,0]});balance(sealed);balance(dry);
  assert.equal(sealed.initialRockJ,0);assert.ok(sealed.waterKg>0);assert.equal(sealed.phase[2].waterKg,0);
  assert.ok(dry.releasedRockJ>0);assert.equal(dry.waterKg,0);
  for(const r of [sealed,dry]){assert.deepEqual(r.wetWindows,[0,0,0]);assert.deepEqual(r.downhillLiquidKg,[0,0]);assert.equal(r.settledGrainsKg,0);}
});
test('zero flux cannot spend a hot rock stock; an empty stock cannot provide nominal 5 W/m²',()=>{
  const shut=run({fluxWm2:0}),empty=run({stockJm2:0});balance(shut);balance(empty);
  assert.equal(shut.rockExhaustedAtS,null);assert.equal(shut.unusedRockJ,5e13);assert.equal(shut.releasedRockJ,0);
  assert.equal(empty.initialRockJ,0);assert.equal(empty.unusedRockJ,0);assert.deepEqual(empty.wetWindows,[0,0,0]);assert.deepEqual(shut.phase,empty.phase);
});
test('H1 and closed H2 have identical causal trajectories, no mass transfer',()=>{
  const a=run({mode:'H1'}),b=run({crackScale:0}); balance(a);balance(b);
  assert.deepEqual(a.phase,b.phase);assert.ok(a.peakLiquidKg[0]>0);assert.equal(a.phase[2].waterKg,0);assert.deepEqual(a.vaporForwardKg,[0,0]);assert.deepEqual(a.downhillLiquidKg,[0,0]);
});
test('H2 only flows from the melt-bearing source: not a river through the third cell',()=>{
  const r=run();balance(r);assert.deepEqual(r.wetWindows,[1,0,0]);assert.ok(r.downhillLiquidKg[0]>5e6&&r.downhillLiquidKg[0]<6e6);
  assert.equal(r.downhillLiquidKg[1],0);assert.ok(r.phase[1].iceKg>9e6);assert.ok(r.phase[2].iceKg>0);assert.ok(r.phase.every(p=>p.liquidKg===0));
  near(r.settledGrainsKg,r.downhillLiquidKg[0]*.001,1e-7);near(r.downhillLiquidDissipationJ,r.downhillLiquidKg[0]*3.71*18,.1);assert.equal(r.outsideConfinementAtS,null);
});
test('same finite energy delivered slowly may never melt even shallow ice',()=>{
  for(const f of [.05,.5,1]){const r=run({fluxWm2:f},12000);balance(r);assert.ok(r.rockExhaustedAtS>0);assert.equal(r.unusedRockJ,0);near(r.releasedRockJ,5e13,30);
    assert.deepEqual(r.wetWindows,[0,0,0]);assert.ok(r.peakK[0]<273.16);assert.equal(r.settledGrainsKg,0);}
});
test('null paths, warmth without enough mobile water, inaccessible thick ice, no tracer',()=>{
  const noFlow=run({liquidScale:0}),gasSealed=run({vaporScale:0}),little=run({initialWater:[1,0,0]}),thick=run({initialWater:[458.5,4,0]}),noSed=run({sedimentKgM2:0});
  assert.equal(noFlow.downhillLiquidKg[0],0);assert.equal(noFlow.settledGrainsKg,0);assert.ok(noFlow.wetEarthDays[0]>0);
  assert.equal(gasSealed.phase[2].waterKg,0);assert.deepEqual(gasSealed.vaporReverseKg,[0,0]);assert.ok(gasSealed.downhillLiquidKg[0]>0);
  assert.equal(little.downhillLiquidKg[0],0);assert.ok(little.wetEarthDays[0]>0);assert.deepEqual(thick.wetWindows,[0,0,0]);
  assert.ok(noSed.downhillLiquidKg[0]>0);assert.equal(noSed.settledGrainsKg,0);for(const r of [noFlow,gasSealed,little,thick,noSed])balance(r);
});
test('a weak lid fails the pressure screen before even the first nominal melt',()=>{
  const r=createHydrothermal({confinementPa:1500}).advanceTo(2*MY_S);
  assert.notEqual(r.outsideConfinementAtS,null);assert.ok(r.peakPorePa>1500);
  assert.ok(r.outsideConfinementAtS/DAY_S<r.firstWetDays[0]);assert.equal(r.pressureStatus,'outside-assumed-seal-not-a-forecast');
});
test('relative starting season matters at identical finite heat, and has no effect with seasonality off',()=>{
  const calc=(o)=>createHydrothermal(o).advanceTo(2*MY_S),warm=calc({}),cold=calc({seasonStartTurns:.5});
  assert.equal(warm.initialRockJ,cold.initialRockJ);near(warm.releasedRockJ,cold.releasedRockJ,2);
  assert.ok(warm.downhillLiquidKg[0]>5e6);assert.ok(cold.peakK[0]<273.16);assert.equal(cold.downhillLiquidKg[0],0);
  assert.deepEqual(calc({seasonScale:0}).phase,calc({seasonScale:0,seasonStartTurns:.5}).phase);
  balance(warm);balance(cold);
});
test('three post-burn Mars years: wet intervals do not recur; opposing seasons reverse vapour transport',()=>{
  const h=createHydrothermal(), ordinary=h.advanceTo(2*MY_S),late=h.advanceTo(5*MY_S);
  const j=createHydrothermal({seasonScale:0}),a=j.advanceTo(2*MY_S),b=j.advanceTo(5*MY_S);
  assert.ok(ordinary.rockExhaustedAtS<ordinary.timeS);assert.equal(ordinary.releasedRockJ,late.releasedRockJ);
  assert.equal(ordinary.wetEarthDays[0],late.wetEarthDays[0]);assert.equal(ordinary.settledGrainsKg,late.settledGrainsKg);
  assert.ok(late.vaporReverseKg[1]-ordinary.vaporReverseKg[1]>100);assert.ok(late.vaporForwardKg[1]-ordinary.vaporForwardKg[1]>190);
  near(b.vaporReverseKg[1],a.vaporReverseKg[1],1e-8);balance(late);balance(b);
});
test('footprint scales extensive stocks but temperatures do not change',()=>{
  const a=run({areaM2:1}),b=run({areaM2:1e6});
  near(a.phase[1].iceKg*1e6,b.phase[1].iceKg,1e-8);near(a.phase[1].K,b.phase[1].K,1e-12);near(a.releasedRockJ*1e6,b.releasedRockJ,1);near(a.downhillLiquidKg[0]*1e6,b.downhillLiquidKg[0],1e-7);
});
test('60/15/5 min convergence on onset, wet duration and liquid crossing; fine pair improves flux',()=>{
  const [a,b,c]=[60,15,5].map(minutes=>run({},300,minutes/60));
  for(const r of [a,b,c])balance(r);
  near(a.downhillLiquidKg[0],c.downhillLiquidKg[0],c.downhillLiquidKg[0]*.01);
  assert.ok(Math.abs(b.downhillLiquidKg[0]-c.downhillLiquidKg[0])<Math.abs(a.downhillLiquidKg[0]-c.downhillLiquidKg[0]));
  near(a.firstWetDays[0],c.firstWetDays[0],.1); near(a.wetEarthDays[0],c.wetEarthDays[0],.2);
});
test('thousand Mars year replay: no refilled stock or reopened flow, persistent adjacent redistribution at matched season',()=>{
  // Resolve the early melt, then coarsen the dry interval for this regression.
  const h=createHydrothermal(),j=createHydrothermal({stockJm2:0});
  const a=h.advanceTo(3*MY_S);j.advanceTo(3*MY_S);
  const b=h.advanceTo(1000*MY_S,DAY_S),cold=j.advanceTo(1000*MY_S,DAY_S);
  balance(b);assert.equal(b.unusedRockJ,0);assert.equal(b.settledGrainsKg,a.settledGrainsKg);assert.equal(b.downhillLiquidKg[0],a.downhillLiquidKg[0]);
  assert.deepEqual(b.wetWindows,a.wetWindows);assert.ok(b.phase[1].iceKg>9e6);assert.ok(b.phase[2].iceKg>1e4);assert.ok(b.phase.every(p=>p.liquidKg===0));
  balance(cold);
  const lensGain=b.phase[1].iceKg-cold.phase[1].iceKg,trapGain=b.phase[2].iceKg-cold.phase[2].iceKg;
  assert.ok(lensGain>5.3e6&&lensGain<5.4e6);
  // The full ice pile is NOT attributable to heat: the unheated trap makes one too.
  assert.ok(cold.phase[2].iceKg>2e4);assert.ok(Math.abs(trapGain)<.02*cold.phase[2].iceKg);
  near(b.phase.reduce((acc,p,i)=>acc+p.waterKg-cold.phase[i].waterKg,0),0,2e-4);
});
