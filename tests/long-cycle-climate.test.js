import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {simulateLongCycle as run,solarCycleAt,frostTemperature,pressureOpacity,POST_IMPULSE_V5_FIXTURE,YEAR_DAYS} from '../src/long-cycle-climate.js';
const at=(a,b,tol=1e-8)=>assert.ok(Math.abs(a-b)<=tol,`${a} vs ${b}`);
const last=(x)=>x.results.at(-1),start=147.43668854461168;
const f=(1-Math.sin(70*Math.PI/180))/2;
test('daily integrated incident solar on a sphere, season symmetry and phase return',()=>{
  for(let d=0;d<YEAR_DAYS;d+=7.1){
    const a=solarCycleAt(d),b=solarCycleAt(d+YEAR_DAYS/2);
    at((1-2*f)*a[0]+f*(a[1]+a[2]),586.2/4);
    at(a[0],b[0]);at(a[1],b[2]);at(a[2],b[1]);
  }
  assert.ok(solarCycleAt(YEAR_DAYS/4)[1]>solarCycleAt(YEAR_DAYS/4)[2]);
});
test('CO2 frost pressure units and domain; opacity fit used only within 6..100',()=>{
  at(frostTemperature(50),163.9315,.0001);
  at(frostTemperature(131),172.6529,.0001);
  assert.ok(frostTemperature(6)<150);assert.equal(frostTemperature(0),null);
  assert.equal(pressureOpacity(131).status,'hypothesis-above-fit');
  assert.equal(pressureOpacity(6).status,'pure-co2-fit-used-as-proxy');
  assert.equal(pressureOpacity(1).status,'hypothesis-below-fit');
  assert.equal(pressureOpacity(6,'reference').tau,pressureOpacity(200,'reference').tau);
  assert.ok(pressureOpacity(150,'variable',.8).tau>pressureOpacity(150,'variable',.265).tau);
});
test('post-source controls have the same air inventory; H0 does not open its deep stock',()=>{
  const world=createWorld(JSON.parse(readFileSync(new URL('./pre-energy-world.json',import.meta.url))));
  const live=world.sample(world.epoch+POST_IMPULSE_V5_FIXTURE.day*DAY);
  assert.equal(live.geology.gas,0);assert.equal(live.geology.heat,0);
  at(live.temp,POST_IMPULSE_V5_FIXTURE.tempC,1e-10);
  for(const [pool,stock] of Object.entries(POST_IMPULSE_V5_FIXTURE.state))assert.deepEqual(live.atmosphere.state[pool],stock);
  const h0=last(run({hypothesis:'H0',years:[1]}));
  for(const hypothesis of ['H1','H2','H3']){
    const r=run({hypothesis,years:[1]});at(r.initial.pressureMbar,start);
    assert.deepEqual(r.initial.airMbarEq,Object.fromEntries(Object.entries(POST_IMPULSE_V5_FIXTURE.state.air).filter(([k])=>k!=='other')));
    assert.equal(last(r).geothermalAfterSourceJm2,0);
    at(last(r).priorEscapedMbarEq,118.9174208305897);
  }
  at(h0.closedDeepMbarEq,260);assert.equal(h0.priorEscapedMbarEq,0);
});
test('H1 reproduces analytic exponential of inherited escape law; H2 and H3 can retain air',()=>{
  const a=run({hypothesis:'H1',years:[1,3,10,100,1000]});
  for(const q of a.results)at(q.totalAirMbar/(start*Math.exp(Math.log1p(-.00045)*q.day)),1,1e-12);
  const b=last(run({hypothesis:'H2',years:[10]})), c=last(run({hypothesis:'H3',years:[10]}));
  assert.ok(b.totalAirMbar>145&&c.totalAirMbar>145);assert.ok(b.annualCO2TurnoverMbarEq>1);
  assert.equal(c.annualCO2TurnoverMbarEq,0); // a counterexample to forcing the desired cycle
});
test('two caps return finite carbon; zero loss and no polar control; atom and physical heat closure',()=>{
  const base={hypothesis:'H3',years:[3],transportScale:.5,escapeMultiplier:0};
  const a=last(run(base)), b=last(run({...base,polarCycle:false}));
  at(a.escapedNewMbarEq,0);at(a.totalAirMbar+a.polarIceMbarEq,start);
  assert.ok(a.annualCO2TurnoverMbarEq>2&&a.annualPSpanMbar>.5);
  assert.equal(b.annualCO2TurnoverMbarEq,0);at(b.totalAirMbar,start);
  for(const x of [a,b]){assert.ok(x.maxAbsElementResidualMbarEq<1e-8);assert.ok(x.maxStepEnergyResidualJm2<.0001);assert.ok(Math.abs(x.energyClosureJm2)/x.solarJm2<1e-9);}
});
test('species-specific stress escape closes the atom ledger and does not invent life or mass',()=>{
  const a=last(run({hypothesis:'H3',years:[10],transportScale:.5,escapeMultiplier:1}));
  const b=last(run({hypothesis:'H3',years:[10],transportScale:.5,escapeMultiplier:1000}));
  assert.ok(b.escapedNewMbarEq>a.escapedNewMbarEq*999);
  assert.ok(b.escapedElementMbarEq.o>b.escapedElementMbarEq.c);
  assert.ok(b.airMbarEq.co>a.airMbarEq.co&&b.airMbarEq.o2>a.airMbarEq.o2);
  assert.ok(b.airMbarEq.n2<a.airMbarEq.n2&&b.airMbarEq.ar<a.airMbarEq.ar);
  assert.ok(b.maxAbsElementResidualMbarEq<1e-8);
});
test('solar-driven seasonal limits are not tuned to positive result; converge across daily and 6h steps',()=>{
  const base={hypothesis:'H3',years:[3],transportScale:.5};
  const a=last(run(base)), b=last(run({...base,stepDays:.25}));
  at(a.annualMeanK,b.annualMeanK,.5);at(a.annualCO2TurnoverMbarEq,b.annualCO2TurnoverMbarEq,.1);
  const c=last(run({...base,transportScale:2}));
  assert.equal(c.annualCO2TurnoverMbarEq,0);
  assert.ok(c.annualMaxLowC<0&&a.annualMaxLowC<0);
});
test('input errors, no remaining deep source, no fractional days for historical law',()=>{
  for(const fn of [()=>run({years:[0]}),()=>run({stepDays:0}),()=>run({hypothesis:'H1',stepDays:.25}),
    ()=>run({lowAlbedo:-.1}),()=>run({hypothesis:'H2',opening:{...POST_IMPULSE_V5_FIXTURE.state,deep:{...POST_IMPULSE_V5_FIXTURE.state.deep,co2:1}}}),
    ()=>run({hypothesis:'H0',tempC:-15})])assert.throws(fn);
});
test('a millennium of recurring seasonal transfer, mass and energy remain finite',()=>{
  const x=last(run({hypothesis:'H3',years:[1,3,10,100,1000],transportScale:.5,escapeMultiplier:1000}));
  assert.ok(x.totalAirMbar>146&&x.totalAirMbar<147&&x.annualCO2TurnoverMbarEq>2);
  assert.ok(x.escapedNewMbarEq>.018&&x.escapedNewMbarEq<.019);
  assert.ok(x.maxAbsElementResidualMbarEq<1e-7);
  assert.ok(Math.abs(x.energyClosureJm2)/x.solarJm2<1e-9);
  assert.ok(x.annualMeanK<273.15);
});
test('prescribed particle escape agrees with an independent kg/s calculation in both thin and thick air',()=>{
  // From the cited particle rates, not from returned mass or an adjustable %
  // of pressure. Composition is the modelled parent ledger (CO2 -> residual CO/O2).
  const atom=1.66053906660e-27, kgPerMbar=100*4*Math.PI*3389500**2/3.71;
  const rates={
    c:atom*12.011*(4.68e23+9.6e22+4.7e23),
    n:atom*14.0067*(3.3e23+5.4e23+2*1.2e23),
    ar:atom*39.948*4.2e22,
    o:atom*((44.0095-28.0101)*4.3e25+(44.0095-12.011)*9.6e22+(28.0101-12.011)*4.7e23)
  };
  for(const hypothesis of ['H0','H3'])for(const multiplier of [1,1000]){
    const r=last(run({hypothesis,years:[10],transportScale:.5,escapeMultiplier:multiplier}));
    for(const [element,kgs] of Object.entries(rates))
      at(r.escapedElementMbarEq[element]*kgPerMbar/(r.day*86400*multiplier),kgs,1e-13);
  }
});
test('empty CO2 donor does not feed photoproducts or ice even under extreme imposed rates',()=>{
  const zero={co2:0,n2:0,ar:0,o2:0,co:0,other:0};
  const r=last(run({years:[1],escapeMultiplier:1e6,
    opening:{air:{...zero,ar:1e-10},deep:zero,bound:zero,escaped:zero}}));
  at(r.escapedElementMbarEq.ar,1e-10,1e-25);
  assert.equal(r.totalAirMbar,0);assert.equal(r.annualCO2TurnoverMbarEq,0);
  for(const k of ['c','n','o'])assert.equal(r.escapedElementMbarEq[k],0);
});
test('matched seasonal controls separate heat transport and a finite retained stock from a new engine of change',()=>{
  const pars={years:[10],transportScale:.5,escapeMultiplier:0};
  const impact=last(run(pars)),
    untouched=last(run({...pars,hypothesis:'H0',h0Physics:'pressure-coupled'})),
    noSeasons=last(run({...pars,seasonalForcing:false}));
  assert.ok(untouched.annualCO2TurnoverMbarEq>impact.annualCO2TurnoverMbarEq);
  assert.ok(impact.totalAirMbar-untouched.totalAirMbar>140);
  at(untouched.closedDeepMbarEq,260,1e-12);
  assert.equal(noSeasons.annualCO2TurnoverMbarEq,0);
  assert.equal(noSeasons.polarIceMbarEq,0);at(noSeasons.totalAirMbar,start);
  assert.ok(impact.annualCO2ToAirMbarEq>1.3);
  at(impact.annualCO2ToIceMbarEq+impact.annualCO2ToAirMbarEq,impact.annualCO2TurnoverMbarEq,1e-12);
  at(impact.annualCO2ToIceMbarEq-impact.annualCO2ToAirMbarEq,impact.annualNetCO2ToIceMbarEq,1e-12);
  at(impact.annualNetCO2ToIceMbarEq,0,1e-9);
});
