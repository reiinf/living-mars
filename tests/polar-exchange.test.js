import test from 'node:test';
import assert from 'node:assert/strict';
import { MARS_AREA_M2 } from '../src/energy.js';
import { ATMOSPHERE_SPECIES, diagnoseAtmosphere } from '../src/atmosphere.js';
import { CO2_LATENT_J_KG as L, POLAR_SCENARIOS, POLAR_LIVE_GATES, co2FrostPressureMbar,
  polarAirBudget, polarExchangeExampleInputs as example, polarExchangeScenario as scene,
  stepPolarExchange as step } from '../src/polar-exchange.js';

const poles = ['north','south'];
const gases = Object.keys(ATMOSPHERE_SPECIES);
const kgPerMbar = 100 * MARS_AREA_M2 / 3.71;
const zeros = () => Object.fromEntries(gases.map(k => [k, 0]));
function near(a, b, tol = 1e-10) {
  assert.ok(Number.isFinite(a) && Number.isFinite(b) && Math.abs(a - b) <= tol,
    `${a} vs ${b} (abs tol ${tol})`);
}
function audit(input, r) {
  const {state: before, forcing} = input;
  assert.equal(r.affectsWorld, false);
  assert.ok(r.state.airKg.co2 >= 0);
  const openingMass = before.airKg.co2 + before.iceKg.north + before.iceKg.south;
  const kgTol = 32 * Number.EPSILON * Math.max(1, openingMass);
  const expectedDelta = r.north.netToAirKg + r.south.netToAirKg;
  near(r.state.airKg.co2 - before.airKg.co2, expectedDelta, kgTol);
  near(r.deltaPressureMbar, expectedDelta / kgPerMbar, kgTol / kgPerMbar);
  near(r.closingPressureMbar - r.openingPressureMbar, r.deltaPressureMbar, 1e-12);
  near(r.state.airKg.co2 + r.state.iceKg.north + r.state.iceKg.south, openingMass, kgTol);
  for (const k of gases.filter(k => k !== 'co2')) assert.equal(r.state.airKg[k], before.airKg[k]);
  const scaleQ = Math.max(1, ...poles.map(k => Math.abs(r[k].suppliedHeatJ)));
  const qTol = kgTol * L + 32 * Number.EPSILON * scaleQ;
  for (const k of poles) {
    const s = r[k], f = forcing[k];
    const q = f.netFluxWm2 * f.areaM2 * forcing.seconds;
    assert.ok(r.state.iceKg[k] >= 0);
    assert.equal(r.state.iceKg[k], s.closingIceKg);
    near(before.iceKg[k] - r.state.iceKg[k], s.netToAirKg, kgTol);
    near(s.suppliedHeatJ, q, qTol);
    near(s.netToAirKg * L, s.latentUsedJ, qTol);
    near(s.suppliedHeatJ, s.latentUsedJ + s.unusedHeatJ, qTol);
    assert.ok(Math.abs(s.latentUsedJ) <= Math.abs(q) + qTol, 'no unfunded phase transition');
    if (s.netToAirKg > 0) {
      assert.ok(q > 0 && s.netToAirKg <= before.iceKg[k] + kgTol);
      assert.ok(s.openingLocalPartialMbar <= s.equilibriumPartialMbar + 1e-12);
      assert.ok(s.closingLocalPartialMbar <= s.equilibriumPartialMbar + 1e-12, 'cannot sublimate past saturation');
    }
    if (s.netToAirKg < 0) {
      assert.ok(q < 0);
      assert.ok(s.openingLocalPartialMbar >= s.equilibriumPartialMbar - 1e-12);
      assert.ok(s.closingLocalPartialMbar >= s.equilibriumPartialMbar - 1e-12, 'cannot deposit past saturation');
    }
  }
  near(r.co2MassResidualKg, 0, kgTol);
  near(r.energyResidualJ, 0, qTol);
}

test('Mars frost curve in Pa→mbar; increases with T and refuses extrapolation/null', () => {
  near(co2FrostPressureMbar(145), 4.060442196096167);
  near(co2FrostPressureMbar(150), 8.439275643362233);
  assert.ok(co2FrostPressureMbar(135) < co2FrostPressureMbar(160));
  for (const t of [134.999, 160.001, 0, 216.58, null, NaN, Infinity, '150']) assert.throws(() => co2FrostPressureMbar(t));
});

test('global weight is not molecular partial pressure; agrees with independent climate-v5 species ledger', () => {
  const air = {...zeros(), co2:3*kgPerMbar, n2:3*kgPerMbar};
  const a = polarAirBudget(air);
  near(a.pressureMbar, 6); near(a.co2WeightMbarEq, 3);
  near(a.co2MoleFraction, 28.0134 / (44.0095 + 28.0134));
  assert.ok(a.co2PartialMbar < a.co2WeightMbarEq);
  const compat = {air:Object.fromEntries(gases.map(k => [k,air[k]/kgPerMbar])), deep:zeros(), escaped:zeros(), bound:zeros()};
  near(a.co2PartialMbar, diagnoseAtmosphere(compat).species.co2.partialMbar);
  assert.deepEqual(polarAirBudget(zeros()), {pressureMbar:0, co2WeightMbarEq:0, co2MoleFraction:null, co2PartialMbar:0});
});

test('opposed poles: one prescribed heat budget per pole, no double-counted pressure or net heat', () => {
  const input = example('opposed'), r = step(input.state, input.forcing);
  assert.deepEqual(r, (({id,title,...v}) => v)(scene()));
  near(r.seconds, 887750); near(r.openingPressureMbar, 6.046134172874313);
  near(r.north.netToAirKg, -3.6111864406779663e12, .01);
  near(r.south.netToAirKg, 6.620508474576271e12, .01);
  near(r.deltaPressureMbar, 0.0007733239028538942);
  near(r.closingCo2PartialMbar, 5.793115174093307);
  assert.equal(r.north.phase, 'deposition'); assert.equal(r.south.phase, 'sublimation');
  near(r.north.unusedHeatJ, 0, 1024); near(r.south.unusedHeatJ, 0, 1024);
  audit(input, r);
});

test('limited seasonal stock leaves excess heat explicit; zero-budget case differs from unknown live forcing', () => {
  const a = scene('stock-limited');
  assert.equal(a.south.netToAirKg, 1e12); assert.equal(a.south.closingIceKg, 0);
  assert.ok(a.south.unusedHeatJ > 0); near(a.south.latentUsedJ, 5.9e17, 100);
  audit(example('stock-limited'), a);
  const b = scene('no-energy'); assert.equal(b.deltaPressureMbar, 0);
  for (const k of poles) assert.equal(b[k].phase, 'none');
  assert.deepEqual(b.state, example().state); audit(example('no-energy'), b);
  assert.equal(POLAR_LIVE_GATES.liveTransferKg, null);
  assert.ok(POLAR_LIVE_GATES.missing.length >= 4);
  assert.ok(POLAR_LIVE_GATES.outsideLedger.includes('buried-CO2'));
  assert.ok(POLAR_LIVE_GATES.outsideLedger.includes('H2O-ice-and-vapour'));
});

test('local partial pCO₂, not total P, determines phase; negative Q cannot warm frost', () => {
  const input = example();
  input.state.airKg = {...zeros(), co2:3*kgPerMbar, n2:3*kgPerMbar};
  input.forcing.south.netFluxWm2 = 0;
  let r = step(input.state, input.forcing);
  assert.ok(r.openingPressureMbar > r.north.equilibriumPartialMbar);
  assert.ok(r.north.openingLocalPartialMbar < r.north.equilibriumPartialMbar);
  assert.equal(r.north.netToAirKg, 0); assert.ok(r.north.unusedHeatJ < 0);
  // Same real masses and surface T; scenario posits higher LOCAL pressure only.
  input.forcing.north.localPressureScale = 1.4;
  r = step(input.state, input.forcing); assert.equal(r.north.phase, 'deposition'); audit(input,r);
  input.forcing.north.netFluxWm2 = 20;
  r = step(input.state, input.forcing); assert.equal(r.north.phase, 'none'); assert.ok(r.north.unusedHeatJ > 0);
});

test('two cooling poles share a finite atmospheric stock and stop at saturation without overshoot', () => {
  const input = example();
  input.state.iceKg = {north:0,south:0};
  input.forcing.south.surfaceK = input.forcing.north.surfaceK;
  input.forcing.north.netFluxWm2 = -15_000; input.forcing.south.netFluxWm2 = -45_000;
  const r = step(input.state, input.forcing);
  near(r.closingCo2PartialMbar, co2FrostPressureMbar(143));
  near(r.south.netToAirKg / r.north.netToAirKg, 3, 1e-13);
  assert.ok(-r.north.netToAirKg - r.south.netToAirKg < input.state.airKg.co2);
  for (const k of poles) { assert.ok(r[k].unusedHeatJ < 0); assert.ok(r[k].closingIceKg > 0); }
  audit(input,r);
  // Reversing argument order or swapping actual hemispheres cannot create priority.
  const swapped = {...input.forcing,north:input.forcing.south,south:input.forcing.north};
  const x = step(input.state,swapped); near(x.north.netToAirKg,r.south.netToAirKg,4);
  near(x.closingPressureMbar,r.closingPressureMbar);
});

test('distinct frost ceilings: only the last still-compatible cold pole deposits when strongly cooled', () => {
  const input = example();
  input.forcing.north.surfaceK = 142; input.forcing.south.surfaceK = 145;
  input.forcing.north.netFluxWm2 = input.forcing.south.netFluxWm2 = -1e5;
  const r = step(input.state,input.forcing);
  near(r.closingCo2PartialMbar, co2FrostPressureMbar(142));
  assert.equal(r.south.netToAirKg,0); assert.ok(r.north.netToAirKg < 0); audit(input,r);
  input.forcing.north.surfaceK = 148; input.forcing.south.surfaceK = 153;
  input.state.iceKg = {north:5e16,south:5e16};
  input.forcing.north.netFluxWm2 = input.forcing.south.netFluxWm2 = 2e5;
  const hot = step(input.state,input.forcing);
  near(hot.closingCo2PartialMbar,co2FrostPressureMbar(153));
  assert.equal(hot.north.netToAirKg,0); assert.ok(hot.south.netToAirKg > 0); audit(input,hot);
});

test('opposing phase transfers can cancel in pressure while real mass and latent heat move', () => {
  const input = example();
  input.forcing.north.netFluxWm2 = -22; input.forcing.south.netFluxWm2 = 22;
  const r = step(input.state,input.forcing); near(r.deltaPressureMbar,0);
  near(r.north.latentUsedJ,-r.south.latentUsedJ,1024); assert.ok(r.south.latentUsedJ > 0);
  audit(input,r);
  // BOTH sites may coexist at exactly the same frost point with balanced opposing Q.
  const t = 150;
  input.state.airKg = {...zeros(),co2:co2FrostPressureMbar(t) * kgPerMbar};
  for (const k of poles) input.forcing[k].surfaceK = t;
  const tied = step(input.state,input.forcing);
  near(tied.north.netToAirKg, r.north.netToAirKg, 16); near(tied.south.netToAirKg,r.south.netToAirKg,16);
  near(tied.deltaPressureMbar,0); audit(input,tied);
});

test('empty air or cap, no active area: no negative stocks and no hidden water/deep-ice feed', () => {
  const a = example(); a.state.airKg = zeros(); a.state.iceKg = {north:0,south:0};
  let r=step(a.state,a.forcing); assert.equal(r.closingPressureMbar,0); audit(a,r);
  a.state.iceKg.south = 1e12; r=step(a.state,a.forcing);
  assert.equal(r.south.netToAirKg,1e12); assert.equal(r.state.airKg.co2,1e12);
  near(r.closingCo2PartialMbar,r.closingPressureMbar); audit(a,r);
  a.forcing.south.areaM2=0; r=step(a.state,a.forcing); assert.equal(r.south.netToAirKg,0); audit(a,r);
});

test('strict distinguishable input units; do not silently make up unknowns or exponent-overflowed budgets', () => {
  for (const mutate of [x=>delete x.state.airKg.ar, x=>x.state.airKg.co2=null, x=>x.state.airKg.o2=-1,
    x=>x.state.airKg.h2o=10, x=>x.state.iceKg.north=Infinity, x=>delete x.state.iceKg.south,
    x=>x.state.iceKg.north=-1, x=>x.state.buriedCo2Kg=1e15, x=>x.forcing.seconds=0,
    x=>delete x.forcing.north.localPressureScale,x=>x.forcing.north.localPressureScale=0,
    x=>x.forcing.north.surfaceK=161, x=>x.forcing.north.areaM2=-1,
    x=>x.forcing.north.areaM2=MARS_AREA_M2, x=>x.forcing.north.netFluxWm2=NaN,
    x=>x.forcing.north.netFluxWm2=Number.MAX_VALUE, x=>x.forcing.south=null,
    x=>{x.state.airKg.co2=Number.MAX_VALUE;x.state.airKg.n2=Number.MAX_VALUE;}]) {
    const a=example(); mutate(a); assert.throws(()=>step(a.state,a.forcing));
  }
  assert.throws(()=>scene('today')); assert.throws(()=>step(null,null));
});

test('all presets reproduce without mutation, date, archive or external state; explicit energy per site', () => {
  for (const s of POLAR_SCENARIOS) {
    const a=example(s.id), before=structuredClone(a);
    for (const v of [a.state.airKg,a.state.iceKg,a.state,a.forcing.north,a.forcing.south,a.forcing]) Object.freeze(v);
    const r=step(a.state,a.forcing); audit(a,r); assert.deepEqual(a,before);
    r.state.airKg.co2=0; assert.deepEqual(example(s.id),before);
    assert.deepEqual(scene(s.id),scene(s.id));
  }
});

test('repeated complementary seasons, including high opposing budgets: positive stocks and closed ledgers', () => {
  let state=example().state; state.iceKg={north:1.6e15,south:2.2e15};
  const co2Opening=state.airKg.co2+state.iceKg.north+state.iceKg.south;
  for (let i=0;i<480;i++) {
    const cold=i%2?'south':'north', warm=i%2?'north':'south';
    const f=example().forcing;
    f.seconds*=0.25+(i%11); f[cold].surfaceK=136+i%11; f[warm].surfaceK=149+i%12;
    f[cold].netFluxWm2=-(40+(i%9)**4); f[warm].netFluxWm2=30+(i%8)**4;
    f[cold].localPressureScale=0.8+(i%5)/10; f[warm].localPressureScale=0.75+(i%7)/12;
    const r = step(state,f); audit({state,forcing:f},r); state = r.state;
  }
  near(state.airKg.co2+state.iceKg.north+state.iceKg.south,co2Opening,512);
});
