import test from 'node:test';
import assert from 'node:assert/strict';
import {harmonicGround as ground, harmonicStorage as storage, intervalResponse,
  annualPredictionFromSol as predict, INSIGHT_WAVE_REFERENCE as r} from '../src/energy-bounds.js';

const approx = (x,y,abs=1e-9) => assert.ok(Math.abs(x-y) <= abs, `${x} != ${y} (±${abs})`);
test('published daily and annual skin depths, using their respective inverted diffusivities', () => {
  for (const [periodSeconds,diffusivityM2s,expected,err] of [
    [r.solSeconds,r.diurnalDiffusivityM2s,.033,.0017],
    [r.orbitalSeconds,r.annualDiffusivityM2s,.828,.0607]
  ]) {
    const params={periodSeconds,diffusivityM2s};
    const h=ground({...params,depthM:0});
    approx(h.skinM,expected,err);
    assert.deepEqual([h.amplitudeRatio,h.lagSeconds],[1,0]);
    const d=ground({...params,depthM:h.skinM});
    approx(d.amplitudeRatio,Math.exp(-1)); approx(d.lagSeconds/periodSeconds,1/(2*Math.PI));
  }
});
test('10 cm filters short variations much more than annual ones', () => {
  const d=ground({periodSeconds:r.solSeconds,diffusivityM2s:r.diurnalDiffusivityM2s,depthM:.1});
  const a=ground({periodSeconds:r.orbitalSeconds,diffusivityM2s:r.annualDiffusivityM2s,depthM:.1});
  approx(d.amplitudeRatio,.04975,2e-5); approx(a.amplitudeRatio,.88625,2e-5);
  approx(d.lagSeconds/3600,11.777,.002); approx(a.lagSeconds/r.solSeconds,12.849,.002);
});
test('two independent scalings: flux ∝ 1/√period, periodic heat amplitude ∝ √period; no net gain', () => {
  const f=p=>storage({periodSeconds:p,thermalInertia:r.surfaceThermalInertia});
  const d=f(r.solSeconds), a=f(4*r.solSeconds);
  approx(d.conductiveFluxPerKWm2,2*a.conductiveFluxPerKWm2);
  approx(a.heatContentAmplitudeJm2K,2*d.heatContentAmplitudeJm2K);
  approx(d.heatContentAmplitudeJm2K*2*Math.PI/r.solSeconds,d.conductiveFluxPerKWm2);
  approx(d.fluxLeadRad+d.heatContentLagRad,Math.PI/2);
  approx(d.meanCycleFluxWm2,0);
});
test('interval solution agrees with independent midpoint complex quadrature', () => {
  for (const p of [r.solSeconds,r.orbitalSeconds]) for(const [topM,bottomM] of [[0,.01],[.017,.3634],[.10,.10],[.8,.800000001],[.3,.5]]) {
    const periodSeconds=p, diffusivityM2s=3.93e-8;
    const h=intervalResponse({periodSeconds,diffusivityM2s,topM,bottomM});
    let re=0, im=0; const n=3000;
    const skinM=Math.sqrt(diffusivityM2s*p/Math.PI);
    for(let i=0;i<n;i++) {
      const u=(topM+(i+.5)*(bottomM-topM)/n)/skinM;
      re+=Math.exp(-u)*Math.cos(u)/n; im-=Math.exp(-u)*Math.sin(u)/n;
    }
    approx(h.amplitudeRatio*Math.cos(h.phaseLagRad),re,4e-8);
    approx(-h.amplitudeRatio*Math.sin(h.phaseLagRad),im,4e-8);
  }
});
test('cross-frequency prediction passes observed seasonal lag without fitting to it', () => {
  const h=predict(); approx(h.bottomM,.36341016,1e-7);
  approx(h.lagSols,22.056,.002); approx(h.amplitudeRatio,.801958,1e-6);
  approx(h.lagSols,r.observedSeasonalLagSols,r.observedSeasonalLagErrorSols);
  // One-at-a-time and joint parameter perturbations are deterministic sensitivity tests.
  const corners=[];
  for(const a of [3.54e-8,4.32e-8]) for(const topM of [.0159,.0181])
    for(const tiltDegrees of [28,32]) corners.push(predict({diffusivityM2s:a,topM,tiltDegrees}).lagSols);
  approx(Math.min(...corners),20.60,.01); approx(Math.max(...corners),23.68,.01);
});
test('invalid inputs do not become plausible values', () => {
  const p={periodSeconds:r.solSeconds,diffusivityM2s:r.diurnalDiffusivityM2s,depthM:0};
  for(const patch of [{periodSeconds:0},{periodSeconds:Infinity},{diffusivityM2s:0},{diffusivityM2s:NaN},{depthM:-1}])
    assert.throws(()=>ground({...p,...patch}),RangeError);
  assert.throws(()=>intervalResponse({...p,topM:2,bottomM:1}),RangeError);
  assert.throws(()=>predict({tiltDegrees:91}),RangeError);
  assert.throws(()=>storage({periodSeconds:r.solSeconds,thermalInertia:0}),RangeError);
});
