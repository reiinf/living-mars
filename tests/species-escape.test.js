import test from 'node:test';
import assert from 'node:assert/strict';
import {v6Escape,ESCAPE_KG_PER_MBAR as KG} from '../src/species-escape.js';
import {augmentedComparison,elements,openFixture} from '../docs/research/Q-02F-species-escape.mjs';
const zeros=()=>({co2:0,n2:0,ar:0,o2:0,co:0,other:0}), ample={co2:135,n2:9,ar:3,o2:.008,co:.3,other:.2};
const sum=r=>Object.values(r).reduce((a,b)=>a+b,0);
const near=(x,y,r=1e-12,a=0)=>assert.ok(Math.abs(x-y)<=a+r*Math.abs(y),x+' != '+y);
test('SI conversion, independent global mass and particle-count references',()=>{
  near(KG,3.89141215317e15,3e-12);
  const x=v6Escape(ample);
  near(x.diagnostics.actualKgS,0.0574794136629,1e-12);
  near(x.diagnostics.actualMbarEqPerDay,1.27620029568e-12,3e-12);
  near(x.removed.n2*KG/86400,(1.2e23*28.0134+(5.4e23+3.3e23)*14.0067)*1.66053906660e-27);
  near(x.diagnostics.energy.wind.actualKgS,.04980405172,8e-11);
  near(x.diagnostics.energy.euv.actualKgS,.00767536194,8e-11);
  near(sum(x.diagnostics.channelKgS),x.diagnostics.actualKgS);
  near(x.diagnostics.energy.wind.capKgS,678.500537,1e-8);
  near(x.diagnostics.energy.euv.capKgS,6785.00537,1e-8);
  assert.deepEqual(x.diagnostics.unresolvedDonors,['o2','other']);
});
test('available mass, no created donors, unknowns not spent & immutable input',()=>{
  assert.deepEqual(v6Escape(zeros()).removed,zeros());
  const input=Object.freeze({...zeros(),n2:1e-16,co2:2e-18,o2:10,other:75});
  const x=v6Escape(input);
  assert.deepEqual(x.removed,{...zeros(),n2:input.n2,co2:input.co2});
  const cal=v6Escape(ample).diagnostics.channelKgS;
  const n=x.diagnostics.channelKgS;
  near(n.nPhoto/n.nSputter,cal.nPhoto/cal.nSputter);
  near(n.n2Sputter+n.nPhoto+n.nSputter,input.n2*KG/86400);
  assert.deepEqual(v6Escape(input),x);
});
test('unknowns or oxygen alone: no represented escape, do not claim perfect retention',()=>{
  const x=v6Escape({...zeros(),o2:10,other:3});
  assert.deepEqual(x.removed,zeros());assert.equal(x.diagnostics.oxygenPartialDeltaMbar,0);
  assert.equal(x.diagnostics.coverage,'resolved-neutral-subset');
});
test('fixed reference under 0.1–1000 mbar, sensitivity scales until constrained; no playback multiplier',()=>{
  for(const p of [.1,6.36,170,1000]){
    const q=Object.fromEntries(Object.entries(ample).map(([k,a])=>[k,a*p/sum(ample)]));
    for(const s of [.1,1,1000]){
      const x=v6Escape(q,{rateMultiplier:s});
      near(x.diagnostics.actualKgS,s*.05747941366292114);
      assert.equal(x.diagnostics.stepSeconds,86400);
    }
  }
});
test('drivers separate; a finite energy cap bounds each class independently',()=>{
  for(const [w,e] of [[0,0],[.0002,0],[0,.002],[1e-12,1e-14],[.0002,.002]]){
    const x=v6Escape(ample,{rateMultiplier:1e9,windFluxWm2:w,euvFluxWm2:e});
    for(const d of Object.values(x.diagnostics.energy)){
      assert.ok(d.minimumWorkW<=d.interceptedW*(1+1e-14));
      assert.ok(d.actualKgS<=d.capKgS*(1+1e-14));
    }
    const ch=x.diagnostics.channelKgS;
    if(!w)for(const k of Object.keys(ch).filter(k=>k!=='nPhoto'))assert.equal(ch[k],0);
    if(!e)assert.equal(ch.nPhoto,0);
    near(x.diagnostics.actualKgS,sum(ch));
  }
});
test('stable pO₂ change: no inferred molecular O₂ loss; sign depends on escaped molecules',()=>{
  // All other parameters, including binding, held fixed. Tiny stocks magnify the change.
  const k={co2:44.0095,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40};
  const p=q=>sum(q)*(q.o2/k.o2)/Object.keys(q).reduce((s,i)=>s+q[i]/k[i],0);
  for(const [gas,sign] of [['co2',-1],['n2',1],['co',1]]){
    const air={...zeros(),o2:1e-9,[gas]:2e-9}, x=v6Escape(air),after=Object.fromEntries(
      Object.keys(k).map(s=>[s,air[s]-x.removed[s]]));
    assert.equal(after.o2,air.o2);assert.equal(Math.sign(x.diagnostics.oxygenPartialDeltaMbar),sign);
    near(x.diagnostics.oxygenPartialDeltaMbar,p(after)-p(air),2e-9,3e-26);
  }
  assert.equal(v6Escape({...ample,o2:0}).diagnostics.oxygenPartialDeltaMbar,0);
});
test('no negative, missing or nonfinite dry inventories/irradiance/multiplier accepted',()=>{
  for(const a of [{},{...ample,ar:-1},{...ample,other:NaN},{...ample,co:Infinity}]){
    assert.throws(()=>v6Escape(a));}
  for(const o of [{rateMultiplier:-1},{windFluxWm2:NaN},{euvFluxWm2:Infinity}])assert.throws(()=>v6Escape(ample,o));
});
test('Q-02E comparator is a different stoichiometric hypothesis; reference rates and retained products',()=>{
  const x=augmentedComparison(openFixture);
  near(x.hotOKgS,1.14240803591,4e-12);near(x.hotCKgS,.00933390271346,1e-12);
  near(x.actualKgS,1.20922135229,2e-12);near(x.retained.co,4.44057003463e-11,1e-12);
  near(x.retained.o2,5.52122129156e-13,1e-12);
  near((x.hotOKgS+x.hotCKgS)/x.actualKgS,.95246576356,1e-11);
  for(const g of ['n2','ar','other'])assert.equal(x.retained[g],0);
  assert.equal(x.direct.removed.o2,0);
});
test('augmented bulk and element conservation, for plentiful, donor-limited and energy-limited states',()=>{
  for(const q of [openFixture,{...zeros(),co2:9e-16},{...zeros(),co2:3e-11,n2:1e-13,co:5e-14,other:1e-4},
    {...zeros(),co:1e-8},zeros()]){
    for(const multiplier of [0,.1,1,1000,1e6]){
      const x=augmentedComparison(q,{rateMultiplier:multiplier});
      const take=elements(x.parentDebits),keep=elements(x.retained);
      for(const k of Object.keys(take))near(keep[k]+x.escapedElements[k],take[k],3e-13,1e-32);
      for(const k of Object.keys(q)){assert.ok(x.after[k]>=0);assert.ok(x.parentDebits[k]<=q[k]*(1+1e-15));}
      near(sum(x.parentDebits),sum(x.retained)+sum(x.escapedElements),1e-13);
      near(sum(q),sum(x.after)+x.actualMbarEqPerDay,1e-14,1e-32);
      const e=x.direct.diagnostics.energy.euv;
      assert.ok(x.hotOKgS+x.hotCKgS+e.actualKgS<=e.capKgS*(1+1e-12));
    }
  }
  const q={...zeros(),co:1e-8,o2:1e-8};const ref=augmentedComparison(q);
  assert.equal(ref.hotOKgS,0);assert.equal(ref.hotCKgS,0);assert.equal(ref.retained.o2,0);
});
