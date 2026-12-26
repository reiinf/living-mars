import test from 'node:test';
import assert from 'node:assert/strict';
import {KG_PER_GLOBAL_MBAR as kg, postSourceInventory as mass, dryCO2Equilibrium as eq, runPostSourceBox as run} from '../src/climate-feedback.js';

const base={totalMbarEq:100,airInitiallyMbarEq:50,days:10*365.25};
const box={...base,initialSurfaceK:253.15,capacityJm2K:1e6,mode:'bulk-mass-sensitivity',kgPerSecond:3};
const at = (a,b,eps=1e-8)=>assert.ok(Math.abs(a-b)<=eps,`${a} vs ${b}`);

test('same finite carbon inventory, sealed, exhausted, in air and stored',()=>{
  at(kg,3.89141215317e15,4e4);
  for(const days of [0,1e-5,1,365.25,36525])for(const mode of ['bulk-mass-sensitivity','v5-fraction']){
    const b={...base,days,mode};if(mode==='bulk-mass-sensitivity')b.kgPerSecond=3;
    const r=mass(b);at(r.airMbarEq+r.storedMbarEq+r.escapedMbarEq,100);
    assert.ok(r.airMbarEq>=0 && r.escapedMbarEq>=0);at(r.storedMbarEq,50);
  }
  const gone=mass({...base,mode:'bulk-mass-sensitivity',kgPerSecond:1e25});
  assert.equal(gone.airMbarEq,0); assert.equal(gone.escapedMbarEq,50);
  assert.equal(mass({...base,mode:'bulk-mass-sensitivity',kgPerSecond:0}).airMbarEq,50);
});
test('daily V5 loss against explicit loop, contemporary scale from units; not two sinks at once',()=>{
  let p=50;for(let i=0;i<3650;i++)p-=p*.00045;
  at(mass({...base,days:3650,mode:'v5-fraction'}).airMbarEq,p);
  at(mass({...base,mode:'v5-fraction'}).presentModeHalfDays,1539.98046832);
  at(mass({...base,mode:'bulk-mass-sensitivity',kgPerSecond:3}).escapedMbarEq,2.432865e-7,1e-13);
  assert.throws(()=>mass({...base,mode:'v5-fraction',kgPerSecond:0}));
});
test('pure-CO2 law has a hard domain, pressure in Pa, absorption and emission balance',()=>{
  assert.equal(eq({airMbarEq:5.999}).surfaceK,null);
  assert.equal(eq({airMbarEq:100.001}).surfaceK,null);
  const a=eq({airMbarEq:6}),b=eq({airMbarEq:50}),c=eq({airMbarEq:100});
  at(a.tau,.0735185,2e-7);at(c.tau,.2645209,2e-7);at(b.surfaceK-a.surfaceK,4.37663,.001);
  for(const x of [a,b,c]){at(x.outgoingWm2,x.absorbedWm2);assert.ok(x.netAtUniformMeltingWm2<0);}
  assert.ok(c.surfaceK>b.surfaceK&&b.surfaceK>a.surfaceK);
  assert.ok(eq({airMbarEq:50,bondAlbedo:.26}).surfaceK<b.surfaceK);
  assert.equal(eq({airMbarEq:50,bondAlbedo:1}).surfaceK,0);
});
test('cooling uses finite initial sensible heat and solar input only; clock and step independence',()=>{
  for(const kgPerSecond of [0,3,3000]){
    const r=run({...box,days:730.5,kgPerSecond});
    assert.equal(r.geologicalInputJm2,0);at(r.solarInputJm2/(730.5*86400),109.9125,.000001);
    at(r.energyClosureJm2,0,.01);at(r.surfaceK,r.equilibriumK,.0001);
    assert.ok(r.surfaceK<box.initialSurfaceK);
  }
  const x={...box,mode:'v5-fraction',kgPerSecond:undefined,days:730.5};
  const fine=run({...x,stepDays:.25}), normal=run(x), coarse=run({...x,stepDays:7});
  at(fine.surfaceK,normal.surfaceK,.001);at(fine.surfaceK,coarse.surfaceK,.005);
  at(fine.finalMass.airMbarEq,coarse.finalMass.airMbarEq);
  const equilibrium=eq({airMbarEq:50}).surfaceK;
  at(run({...box,days:730.5,kgPerSecond:0,initialSurfaceK:equilibrium}).surfaceK,equilibrium);
});
test('past verified pressure range return only mass, not guessed temperature; validate inputs',()=>{
  const r=run({...box,mode:'v5-fraction',kgPerSecond:undefined,days:100*365.25});
  assert.equal(r.status,'outside-fit');assert.equal(r.surfaceK,null);assert.ok(r.finalMass.airMbarEq<.001);
  for(const f of [()=>mass({...box,totalMbarEq:40}),()=>mass({...box,days:-1}),
    ()=>mass({...box,kgPerSecond:NaN}),()=>eq({airMbarEq:50,bondAlbedo:1.01}),
    ()=>run({...box,capacityJm2K:0}),()=>run({...box,stepDays:0})])assert.throws(f);
});
