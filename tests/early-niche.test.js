import test from 'node:test';
import assert from 'node:assert/strict';
import {basalResponseFraction as f, coldLensScreen as lens, earlyNicheBenchmarks as bench,
  frostExchange as frost, saturationOverIcePa as ps} from '../src/early-niche.js';
const near=(x,y,tol=1e-10)=>assert.ok(Math.abs(x-y)<=tol, `${x} not within ${tol} of ${y}`);
const d=86400, base={sourceJ:1.008e17,share:.0001,footprintM2:1e6,basalFluxWm2:20,
  seconds:7*d,surfaceK:210.15,soilDepthM:.3,conductivityWmK:.039,diffusivityM2s:3.93e-8,
  iceKgM2:1,pressurePa:700};
// Independent explicit finite difference: dT/dt=d²T/dz², T(0)=0, dT/dz(1)=1.
function finiteDifference(fo){
  const n=80, dx=1/n, steps=Math.ceil(fo/(.35*dx*dx)), r=fo/(steps*dx*dx);
  let a=new Float64Array(n+1), b=new Float64Array(n+1);
  for(let i=0;i<steps;i++){
    for(let j=1;j<n;j++) b[j]=a[j]+r*(a[j-1]-2*a[j]+a[j+1]);
    b[n]=a[n]+2*r*(a[n-1]+dx-a[n]); [a,b]=[b,a];
  } return a[n];
}
test('cold plate analytical response agrees with independent diffusion solver; initial and steady limits',()=>{
  assert.equal(f(0),0); for (const fo of [.008,.015,.25,.9]) near(f(fo),finiteDifference(fo),.0004);
  near(f(1e-8),2e-4/Math.sqrt(Math.PI));near(f(30),1); near(f(.0099999999),f(.0100000001),2e-9);
});
test('no heat out of nowhere; footprint, share and finite stock cap the same single delivery',()=>{
  const hi=lens(base),cases=[{...base,sourceJ:0},{...base,share:0},{...base,seconds:0},{...base,basalFluxWm2:0}];
  for(const p of cases){const r=lens(p);assert.equal(r.inputJm2,0); assert.equal(r.dryBasePeakK,p.surfaceK);assert.equal(r.liquidUpperDuringWindowKgM2,0);}
  near(hi.heaterOnSeconds/d,5+5/6); near(hi.inputJm2,10080000); near(hi.inputJm2+hi.unspentJm2,hi.budgetJm2);
  near(lens({...base,footprintM2:2e6}).budgetJm2,hi.budgetJm2/2);
  near(lens({...base,seconds:365*d}).inputJm2,hi.inputJm2);
});
test('cold substrate can prevent melting even when ice-only energy bill would pass',()=>{
  const rows=bench();for (const row of rows.slice(0,3)) assert.equal(row.high.status,'no-go-in-this-test');
  near(rows[0].high.dryBasePeakK-base.surfaceK,.08437,.001);near(rows[0].high.inputJm2,11491.2);
  assert.ok(rows[1].high.inputJm2>rows[1].high.meltCostJkg);near(rows[1].high.steadyThresholdWm2,8.19);
  near(rows[2].high.dryBasePeakK-273.15,-18.59,.01);assert.equal(rows[3].low.status,'no-go-in-this-test');
  assert.equal(rows[3].high.status,'not-ruled-out');near(rows[3].high.dryBasePeakK-273.15,18.29,.01);
  assert.equal(rows[3].high.liquidUpperDuringWindowKgM2,1);near(lens({...base,iceKgM2:.001}).liquidUpperDuringWindowKgM2,.001);
});
test('lasting thermal memory is not guaranteed: bare plate after exhaustion approaches its original state',()=>{
  const warm=lens(base),early=lens({...base,seconds:4*d}),late=lens({...base,seconds:90*d});
  assert.equal(early.dryBasePeakK,early.dryBaseAtHorizonK);
  near(warm.dryBaseAtHorizonK-273.15,-10.61,.01);near(late.dryBasePeakK,warm.dryBasePeakK);
  assert.ok(late.dryBaseAtHorizonK>base.surfaceK && late.dryBaseAtHorizonK-base.surfaceK <.022);
});
test('known absence, indeterminate inventory, and unconfined pressure failure are distinct',()=>{
  const missing=lens({...base,iceKgM2:null,pressurePa:null});assert.equal(missing.status,'undetermined');
  assert.equal(missing.liquidUpperDuringWindowKgM2,null);assert.deepEqual(missing.unknowns,['accessible-ice','local-pressure']);
  assert.deepEqual(lens({...base,iceKgM2:0}).reasons,['no-ice']);
  for (const pressurePa of [0,500,611.657])assert.deepEqual(lens({...base,pressurePa}).reasons,['no-open-pure-liquid-window']);
  assert.equal(lens({...base,pressurePa:611.658}).status,'not-ruled-out');
});
const parcel={gasK:200,surfaceK:190,headspaceM3M2:1,iceKgM2:0,vaporKgM2:.04/(461.5*200),heatingJm2:1,coolingJm2:1};
test('night frost, day sublimation at −72 °C, no new water or net heat across this reversible bound',()=>{
  near(ps(201.15),.1938968,1e-6);near(ps(190),.03237758,1e-6);
  const night=frost(parcel),day=frost({...parcel, surfaceK:201.15,iceKgM2:night.iceKgM2,vaporKgM2:night.vaporKgM2});
  near(night.iceKgM2*1e6,.082583,.00001);near(day.iceKgM2,0);near(day.vaporKgM2,parcel.vaporKgM2);
  near(day.vaporKgM2+day.iceKgM2,night.vaporKgM2+night.iceKgM2);near(night.latentAbsorbedJm2,-day.latentAbsorbedJm2);
  assert.ok(day.partialAfterPa<day.eqPa); // all frost exhausted; cannot invent more to reach saturation
});
test('no donor or heat/sink means no phase exchange; finite latent budget caps both directions',()=>{
  const dry=frost({...parcel,vaporKgM2:0}), noCooling=frost({...parcel,coolingJm2:0});
  assert.equal(dry.vaporKgM2+dry.iceKgM2,0); near(noCooling.vaporKgM2,parcel.vaporKgM2);
  const cloudy=frost({...parcel,coolingJm2:.01});near(cloudy.latentAbsorbedJm2,-.01);
  const out=frost({...parcel,surfaceK:220,iceKgM2:.001,vaporKgM2:0,heatingJm2:.01});
  near(out.latentAbsorbedJm2,.01);assert.ok(out.iceKgM2>0);near(out.iceKgM2+out.vaporKgM2,.001);
});
test('invalid numbers, units and unknown values do not fall back to a live pool',()=>{
  for (const bad of [{sourceJ:-1},{share:1.1},{seconds:Infinity},{iceKgM2:undefined},{pressurePa:NaN},{soilDepthM:0},{surfaceK:280}])
    assert.throws(()=>lens({...base,...bad}),RangeError);
  for (const T of [110,274,NaN]) assert.throws(()=>ps(T),RangeError);
  assert.throws(()=>frost({...parcel,coolingJm2:-1}),RangeError);
});
