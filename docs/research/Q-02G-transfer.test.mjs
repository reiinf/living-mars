/*
 * Independent closed-box escape/rounding checks, no live or forced future events.
 * Keep in docs/research next to Q-02G-audit.mjs; run node --test docs/research/Q-02G-transfer.test.mjs
 */
import test from 'node:test';
import assert from 'node:assert/strict';
import {openAtmosphere,stepAtmosphere} from '../../src/atmosphere.js';
import {v6Escape} from '../../src/species-escape.js';
import {qPerDay,trackedKgS,names,diag,map} from './Q-02G-audit.mjs';
const ulp=x=>x ? 2**(Math.floor(Math.log2(Math.abs(x)))-52) : Number.MIN_VALUE;
const nearUlp=(a,b,limit)=>assert.ok(Math.abs(a-b)<=limit,a+' vs '+b+', abs limit '+limit);
// All selected dry donors far from exhaustion. Former life, oxidation, deep source,
// and climate deliberately disabled. 7 is past escaped column weight, not a new loss.
function box(){
 const s=openAtmosphere(160,.2,0);for(const k of names)s.escaped[k]=7;
 return s;
}
const opts={tempC:-60,weather:1,volatiles:0,initialGasMbarEq:0,oxygenOxidationFraction:0,compensateEscape:true,escapeOperator:v6Escape};
test('10000 independent model days: tiny flow is not rounded into a false gain/loss, and carry is not a physical flux',()=>{
 const initial=box();let s=initial,carry;const n=10000,requested=v6Escape(initial.air);
 const z=air=>v6Escape(air,{windFluxWm2:0,euvFluxWm2:0});let worstAirRel=0,worstEscRel=0;
 for(let t=0;t<n;t++){
    const d=stepAtmosphere(s,{...opts,escapeCarry:carry});
    for(const k of names){
      assert.equal(d.flows.escaped[k],requested.removed[k]); // same physical flux each step, irrespective of carry
      assert.equal(d.flows.degassed[k],0);assert.equal(d.flows.bound[k],0);
    }
    assert.equal(d.escapeDiagnosis.actualMbarEqPerDay,requested.diagnostics.actualMbarEqPerDay);
    s=d.state;carry=d.escapeCarry;
    if(t===2977){ // paused driver must not spend phantom mass to "settle" a residual.
      const saved=structuredClone(s),oldCarry=structuredClone(carry);
      for(let j=0;j<37;j++){const empty=stepAtmosphere(s,{...opts,escapeOperator:z,escapeCarry:carry});s=empty.state;carry=empty.escapeCarry;
        assert.ok(Object.values(empty.flows.escaped).every(x=>x===0));}
      assert.deepEqual(s,saved);assert.deepEqual(carry,oldCarry);
    }
 }
 for(const k of names){
   const exactFlow=n*requested.removed[k],independent=n*qPerDay(trackedKgS[k]);
   if(!exactFlow){assert.equal(s.air[k],initial.air[k]);assert.equal(s.escaped[k],initial.escaped[k]);continue;}
   assert.ok(Math.abs(exactFlow/independent-1)<2e-8);
   nearUlp(s.air[k],initial.air[k]-exactFlow,ulp(initial.air[k]));
   nearUlp(s.escaped[k],initial.escaped[k]+exactFlow,ulp(initial.escaped[k]));
   const deltaAir=initial.air[k]-s.air[k],deltaEsc=s.escaped[k]-initial.escaped[k];
   assert.ok(deltaAir>0&&deltaEsc>0);worstAirRel=Math.max(worstAirRel,Math.abs(deltaAir/exactFlow-1));
   worstEscRel=Math.max(worstEscRel,Math.abs(deltaEsc/exactFlow-1));
 }
 assert.ok(worstAirRel<1e-5&&worstEscRel<1e-5,{worstAirRel,worstEscRel});
});
test('a debit may reach zero but cannot consume another reservoir, overdraw an empty one, or repay a carried residual as physical mass',()=>{
 const s=box();const tiny=1e-18;s.air.co=tiny;
 const d=stepAtmosphere(s,{...opts});assert.equal(d.flows.escaped.co,tiny);assert.equal(d.state.air.co,0);assert.equal(d.escapeCarry.air.co,0);
 const e=stepAtmosphere(d.state,{...opts,escapeCarry:d.escapeCarry});assert.equal(e.flows.escaped.co,0);assert.equal(e.state.air.co,0);
 // Optional dry reservoirs are not surrogate donors.
 const rare=map(()=>0);rare.o2=1;rare.other=2;assert.equal(v6Escape(rare).diagnostics.actualKgS,0);
});
test('no oxygen invents its way in or out: pO2 composition-only change can have either sign',()=>{
 for(const [donor,sign] of [['co2',-1],['co',1]]){
  const a=map(()=>0);a.o2=1e-9;a[donor]=1e-8;
  const r=v6Escape(a),b=map(k=>a[k]-r.removed[k]);
  assert.equal(a.o2,b.o2);assert.equal(Math.sign(r.diagnostics.oxygenPartialDeltaMbar),sign);
  const direct=diag(b).partial.o2-diag(a).partial.o2;
  assert.ok(Math.abs(r.diagnostics.oxygenPartialDeltaMbar-direct)<2e-24);
 }
});
