import test from 'node:test';import assert from 'node:assert/strict';
import {weights,DAY,YEAR,L,G,S0,KG_PER_MBAR,saturation,frost,geometry,solar,partial,capBurden,phaseStep,runStep,begin} from './polar.mjs';
import {native,replay,frozen} from './experiment.mjs';
const a=(x,y,tol=1e-8)=>assert.ok(Math.abs(x-y)<=tol,`${x} != ${y} ±${tol}`);
const zero=()=>Array(5).fill(0),T=t=>Array(5).fill(t),carbon=(z=6)=>({co2:z,n2:0,ar:0,o2:0,co:0,other:0}),k=5.5e-8,C=2e6;
test('units, laboratory vapour line on both sides of old fit seam; no out-of-range thermodynamics',()=>{
  a(KG_PER_MBAR,3.8914e15,3e11);a(frost(1013.25),194.6855,.0002);
  for(const p of [6.06,50,100,200]){a(saturation(frost(p)),p,1e-8);}
  for(const p of [50,100,200])a(frost(p),3.494+1301.679/(6.81228-Math.log10(p/1000)),.15);
  a(saturation(216.592),5179.5);assert.equal(frost(0),null);assert.equal(frost(6000),null);
  assert.throws(()=>saturation(230));assert.throws(()=>saturation(60));
});
test('mass-equivalent qCO2 is not its partial pressure in mixed gas',()=>{
  const q={...carbon(70),n2:30};a(partial(q),100*(70/44.0095)/(70/44.0095+30/28.0134));
  assert.ok(partial(q)<70);a(partial(carbon()),6);assert.throws(()=>partial({...q,n2:-1}));a(partial(carbon(0)),0);
});
test('equal-area bands, net S/4, two alternative orbits both tied to genesis +12° N rising',async()=>{
  a(weights.reduce((a,b)=>a+b),1,1e-14);
  const {solarAt}=await import('../../../../src/solar.js');
  const e=Date.parse('2026-12-25T17:18:24.945Z');
  for(const day of [0,45,245,735.5,3652])a(geometry(day).decl*180/Math.PI,solarAt(e,e+day*DAY*1000).lat,1e-11);
  for(const orbit of ['world','eccentric']){a(geometry(0,orbit).decl*180/Math.PI,12,1e-10);
    assert.ok(geometry(1,orbit).decl>geometry(0,orbit).decl);
    for(const d of [5,75,180,365]){const f=solar(d,orbit);
      a(f.reduce((a,x,i)=>a+x*weights[i],0),geometry(d,orbit).S/4,1e-9);
      assert.ok(f.every(x=>x>=0));}
    const m=solar(0,orbit,false),x=Array(5).fill(0);
    for(let d=0;d<YEAR;d++)solar(d+.5,orbit).forEach((v,i)=>x[i]+=v/YEAR);
    x.forEach((v,i)=>a(v,m[i],1e-8));}
  assert.ok(geometry(0,'eccentric').orbitLongitude>0);
});
test('simultaneous opposite seasons: energy after Tf drives equal-area exchange, no spurious pressure change',()=>{
  const q=carbon(10),tf=frost(10),F=T(k*tf**4),m=[0,12,12,0,0];
  F[1]+=20; F[2]+=20; F[3]-=20; F[4]-=20;
  const r=phaseStep(q,m,T(tf),F,k,C,DAY);
  for(const i of [1,2])a(r.delta[i],-20*DAY/L,2e-8);
  for(const i of [3,4])a(r.delta[i],20*DAY/L,2e-8);
  for(const v of r.T)a(v,tf,1e-9);a(r.q.co2,10,1e-10);
  assert.ok(r.energyResidualLocalJm2.every(v=>Math.abs(v)<1e-5));
});
test('shared gas shortage changes the closing frost point; solvent never overspent or taken from inert gas',()=>{
  const q={...carbon(.05),n2:.1},t=frost(partial(q)),F=T(k*t**4-220),r=phaseStep(q,zero(),T(t),F,k,C,DAY);
  assert.ok(r.delta.slice(1).every(v=>v>0));assert.ok(r.q.co2>=0&&r.q.co2<.05);
  a(r.q.co2+capBurden(r.ice),.05,1e-12);a(r.q.n2,.1);
  assert.ok(r.frostK<t);for(const v of r.T.slice(1))a(v,r.frostK,1e-7);
});
test('warm ice exhausts, zero stock cannot supply sublimation, vacuum does not make frost',()=>{
  const q=carbon(50),T0=frost(50),m=[0,.01,0,0,0],F=T(k*T0**4+35);
  const r=phaseStep(q,m,T(T0),F,k,C,DAY);a(r.ice[1],0);a(r.delta[1],-.01);a(r.delta[2],0);
  assert.ok(r.T[1]>r.frostK);
  const v=phaseStep(carbon(0),zero(),T(165),F,k,C,DAY);a(v.q.co2,0);a(capBurden(v.ice),0);
  const c=phaseStep(carbon(0),m,T(190),F,k,C,DAY);assert.ok(c.q.co2>0);a(c.q.co2+capBurden(c.ice),capBurden(m),1e-14);
});
test('pole ordering is irrelevant; explicit energy and per-step mass closure across mixed samples',()=>{
  const swap=x=>[x[0],x[3],x[4],x[1],x[2]];
  for(let n=0;n<31;n++){
    const q={...carbon(6+6*n),n2:n*.2},m=[0,n%6,2.4,.11*n,2.7],t=[220,145+n,152+n,200-n,172+n*.3],F=[95,8+n,25+n*2,53-n,30+2*n];
    const x=phaseStep(q,m,t,F,k,C,DAY),y=phaseStep(q,swap(m),swap(t),swap(F),k,C,DAY);
    a(x.q.co2+capBurden(x.ice),q.co2+capBurden(m),2e-11);a(x.q.co2,y.q.co2,1e-9);
    assert.ok(x.energyResidualLocalJm2.every(z=>Math.abs(z)<1e-5));assert.ok(x.ice.every(z=>z>=0));
    swap(y.ice).forEach((v,i)=>a(x.ice[i],v,1e-7));}
});
test('invalid inputs refuse to invent energy, stock, or a liquid CO2 branch',()=>{
  assert.throws(()=>phaseStep(carbon(6000),zero(),T(190),T(100),k,C,DAY));
  assert.throws(()=>phaseStep(carbon(),[-1,0,0,0,0],T(150),T(0),k,C,DAY));
  assert.throws(()=>runStep(begin(carbon()),{albedo:.95,frostAlbedo:.1}));
});
const ctx=await native();
test('actual V6 initial 6.36 mbar, zero assigned polar stock; hold fixed totals, not a calendar trigger',()=>{
  const x=ctx.sample(0);assert.equal(x.pressure,6.36);const a0=begin(x.atmosphere.state.air,x.temp);
  a(capBurden(a0.ice),0);assert.deepEqual(a0.q,x.atmosphere.state.air);
  const x2=ctx.sample(3652),cold=frozen(x2,{day:3652,years:3,transport:.35}),no=frozen(x2,{day:3652,years:3,transport:.35,seasons:false}),nom=frozen(x2,{day:3652,years:3});
  assert.ok(cold.last.capPeak.every(v=>v>1));assert.ok(cold.last.capMin.every(v=>v===0));
  assert.deepEqual(no.last.capPeak,[0,0]);assert.deepEqual(nom.last.capPeak,[0,0]);
  assert.ok(Math.abs(cold.globalNetBudgetErrorJm2)<.01);
});
test('V6 no phase reproduces canonical air and source; replay and substep invariance; one-way valve stress',()=>{
  const no=replay(ctx,{years:4,phase:false}),a1=replay(ctx,{years:4,transport:.35,backPressure:'air'}),a2=replay(ctx,{years:4,transport:.35}),half=replay(ctx,{years:4,transport:.35,stepDays:.5});
  for(const x of no.snap){a(x.P,x.canonicalPressure,1e-8);}
  assert.ok(a1.ending.deep<a2.ending.deep-.5);a(no.ending.deep,a2.ending.deep,1e-8);
  a(a2.last.pMin,half.last.pMin,.01);a(a2.last.capPeak[0],half.last.capPeak[0],.015);
  for(const r of [no,a1,a2,half]){assert.ok(r.all.maxMassErr<1e-8);assert.ok(Math.abs(r.globalNetBudgetErrorJm2)<.02);}
});
import {polarFrostDiagnostic as readFrost} from '../../../../src/cycles/polar.js';
test('selected view: no clock, no future climate or reservoir writes; identical on returning the archive cursor',()=>{
  const past=ctx.sample(0),d45=ctx.sample(45.25),bytes=JSON.stringify(d45);
  const a=readFrost(d45),b=readFrost(past),c=readFrost(d45);
  assert.deepEqual(a,c);assert.notDeepEqual(a,b);assert.equal(JSON.stringify(d45),bytes);
  assert.equal(a.status,'ok');assert.equal(a.massKg,null);assert.equal(a.affectsWorld,false);
  assert.equal(a.modelDay,45.25);a.bands.forEach(x=>assert.ok(x.minK<=x.nominalK&&x.nominalK<=x.maxK));
  assert.deepEqual(a,readFrost({pCO2Mbar:d45.atmosphere.diagnostics.species.co2.partialMbar,
    pressureMbar:d45.pressure,meanTemperatureK:d45.temp+273.15,modelDay:d45.age}));
  const q=d45.atmosphere.state.air.co2;assert.notEqual(a.pCO2Mbar,q);
  assert.equal(readFrost({pCO2Mbar:150}).status,'threshold-only');
  assert.equal(readFrost({pCO2Mbar:150}).bands.length,0);
  assert.equal(readFrost({pCO2Mbar:0}).frostK,null);
  assert.equal(readFrost({pressure:150,age:10,temp:-20}).status,'unavailable');
  assert.equal(readFrost({pCO2Mbar:5500}).status,'unavailable');
  assert.equal(readFrost({pCO2Mbar:201,pressureMbar:220,modelDay:9,meanTemperatureK:190}).status,'threshold-only');
  assert.equal(readFrost({pCO2Mbar:100,pressureMbar:90,modelDay:9,meanTemperatureK:190}).status,'threshold-only');
});
