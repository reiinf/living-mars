import test from 'node:test';
import assert from 'node:assert/strict';
import {openAtmosphere,stepAtmosphere,diagnoseAtmosphere,observeAtmosphere,ATMOSPHERE_SPECIES,ATMOSPHERE_PARAMETERS} from '../src/atmosphere.js';

const keys=Object.keys(ATMOSPHERE_SPECIES),reservoirs=['air','deep','bound','escaped'];
const sum=x=>keys.reduce((a,k)=>a+x[k],0);
const perSpecies=(s,k)=>reservoirs.reduce((a,r)=>a+s[r][k],0);
const near=(a,b,tol=2e-10)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,`${a} vs ${b}, tolerance=${tol}`);
const forcing={tempC:-52,weather:1,volatiles:1,initialGasMbarEq:260};
function audit(s,d=diagnoseAtmosphere(s)){
  for(const r of reservoirs){
    for(const k of keys)assert.ok(Number.isFinite(s[r][k])&&s[r][k]>=0,`${r}.${k}`);
    near(d.totals[r],sum(s[r]));
  }
  near(d.pressureMbar,sum(s.air));
  near(keys.reduce((a,k)=>a+d.species[k].partialMbar,0),d.pressureMbar);
  const molTotal=keys.reduce((a,k)=>a+s.air[k]/ATMOSPHERE_SPECIES[k].molarMass,0);
  for(const k of keys){
    const x=d.species[k];near(x.kgM2,s.air[k]*100/3.71);
    near(x.moleFraction,molTotal?s.air[k]/ATMOSPHERE_SPECIES[k].molarMass/molTotal:0);
    near(x.partialMbar,d.pressureMbar*x.moleFraction);near(x.weightMbarEq,s.air[k]);
  }
  if(molTotal){
    near(d.meanMolarMass,d.pressureMbar/molTotal);
    near(keys.reduce((a,k)=>a+d.species[k].moleFraction,0),1);
  }else assert.equal(d.meanMolarMass,null);
}
test('migration preserves old total and actual pO₂, not a fictional SAM O₂ replacement',()=>{
  for(const [p,o,deep] of [[11.765132,.007829017,255.45],[6.36,.008268,260],[140,0,20],[1,1,0],[0,0,7]]){
    const s=openAtmosphere(p,o,deep),d=diagnoseAtmosphere(s);
    near(d.pressureMbar,p);near(d.oxygenMbar,o);near(d.totals.deep,deep);
    assert.equal(d.totals.bound,0);assert.equal(d.totals.escaped,0);
    assert.equal(s.deep.o2,0);assert.equal(s.air.other,0);
    if(p>o)near(d.species.co2.moleFraction/d.species.n2.moleFraction,95.1/2.59);
    audit(s,d);
  }
  assert.throws(()=>openAtmosphere(4,5,0));assert.throws(()=>openAtmosphere(1,-1,260));
});
test('weight is not partial pressure: two equal masses give unequal mole fractions',()=>{
  const s=openAtmosphere(0,0,0);s.air.n2=5;s.air.co2=5;
  const d=diagnoseAtmosphere(s);
  near(d.pressureMbar,10); assert.ok(d.species.n2.partialMbar>5);
  assert.ok(d.species.co2.partialMbar<5);
  near(d.species.n2.partialMbar/d.species.co2.partialMbar,44.0095/28.0134);
  audit(s,d);
});
test('every flow goes out of a source and into an explicit sink, with exact partial decomposition',()=>{
  const s=openAtmosphere(11.9,.0078,255.4),old=structuredClone(s),d0=diagnoseAtmosphere(s);
  const x=stepAtmosphere(s,forcing),f=x.flows,n=x.state,d=x.diagnostics;
  assert.deepEqual(s,old);
  for(const k of keys){
    near(s.deep[k]-n.deep[k],f.degassed[k]);near(n.bound[k]-s.bound[k],f.bound[k]);
    near(n.escaped[k]-s.escaped[k],f.escaped[k]);
    near(n.air[k]-s.air[k],f.degassed[k]-f.bound[k]-f.escaped[k]);
    near(perSpecies(n,k),perSpecies(s,k));
  }
  near(d.pressureMbar-d0.pressureMbar,x.degassedMbarEq-x.escapedMbarEq-x.boundMbarEq);
  near(d.oxygenMbar-d0.oxygenMbar,Object.values(x.oxygenPartialChanges).reduce((a,b)=>a+b,0));
  near(d.species.co2.partialMbar-d0.species.co2.partialMbar,Object.values(x.carbonDioxidePartialChanges).reduce((a,b)=>a+b,0));
  assert.equal(f.degassed.o2,0);assert.ok(n.air.o2<=s.air.o2);
  assert.equal(f.bound.co2,0);
  audit(n,d);
});
test('oxygen partial pressure can change on mixing alone while its mass stays unchanged',()=>{
  const s=openAtmosphere(15,.008,260),d0=diagnoseAtmosphere(s);
  const x=stepAtmosphere(s,{...forcing,escapeFraction:0,oxygenOxidationFraction:0});
  assert.equal(x.state.air.o2,s.air.o2);
  near(x.diagnostics.oxygenMbar-d0.oxygenMbar,x.oxygenPartialChanges.mixing);
  assert.notEqual(x.oxygenPartialChanges.mixing,0);
  assert.equal(x.oxygenPartialChanges.binding,0);assert.equal(x.oxygenPartialChanges.escape,0);
  audit(x.state,x.diagnostics);
});
test('sterile zero-O₂ world: degassing and evaporation never invent oxygen',()=>{
  let s=openAtmosphere(10,0,2);
  for(let i=0;i<365;i++){
    const x=stepAtmosphere(s,forcing); assert.equal(x.diagnostics.oxygenMbar,0); assert.equal(x.flows.degassed.o2,0);
    assert.equal(perSpecies(x.state,'o2'),0);s=x.state;
  }
});
test('finite source limits degassing; high pressure and disabled release are zero-source controls',()=>{
  const zero=openAtmosphere(6.36,.008268,0);
  const z=stepAtmosphere(zero,forcing);assert.equal(z.degassedMbarEq,0);assert.equal(z.diagnostics.totals.deep,0);
  const pinched=stepAtmosphere(openAtmosphere(210,.1,100),forcing);
  assert.equal(pinched.degassedMbarEq,0);
  const tiny=openAtmosphere(10,0,.001);
  const off=stepAtmosphere(tiny,{...forcing,volatiles:0});assert.equal(off.degassedMbarEq,0);
  const depleted=stepAtmosphere(tiny,{...forcing,weather:1e6});
  near(depleted.degassedMbarEq,.001);assert.equal(depleted.diagnostics.totals.deep,0);
  assert.equal(stepAtmosphere(depleted.state,forcing).degassedMbarEq,0);
});
test('mineral uptake saturates finite capacity, leaving subsequent oxygen unless other sinks act',()=>{
  const a=openAtmosphere(100,30,0),opt={...forcing,escapeFraction:0,oxygenOxidationFraction:1,oxygenBindingCapacityMbarEq:.001};
  const b=stepAtmosphere(a,opt);near(b.boundMbarEq,.001);near(b.state.bound.o2,.001);
  assert.equal(b.diagnostics.oxygenBindingRemainingMbarEq,0);
  const c=stepAtmosphere(b.state,opt);near(c.boundMbarEq,0); near(c.state.air.o2,b.state.air.o2);
  assert.equal(diagnoseAtmosphere(c.state,opt).oxygenBindingRemainingMbarEq,0);
  const d=stepAtmosphere(a,{...opt,oxygenBindingCapacityMbarEq:0});assert.equal(d.boundMbarEq,0);
});
test('fractional observations interpolate reservoirs, not partial pressures; no future leakage at f=0',()=>{
  const s=openAtmosphere(9,.009,30),x=stepAtmosphere(s,forcing);
  const a=observeAtmosphere(s,x.state,0),b=observeAtmosphere(s,x.state,1),m=observeAtmosphere(s,x.state,.37);
  assert.deepEqual(a,{state:s,diagnostics:diagnoseAtmosphere(s)});
  assert.deepEqual(b,{state:x.state,diagnostics:x.diagnostics});
  for(const r of reservoirs)for(const k of keys)near(m.state[r][k],s[r][k]+(x.state[r][k]-s[r][k])*.37);
  for(const k of keys)near(perSpecies(m.state,k),perSpecies(s,k));
  audit(m.state,m.diagnostics);
  assert.throws(()=>observeAtmosphere(s,x.state,1.1));
});
test('vacuum after complete escape is finite, and can refill only from recorded deep stock',()=>{
  const a=openAtmosphere(6.36,.008268,0),r=stepAtmosphere(a,{...forcing,escapeFraction:1});
  assert.equal(r.diagnostics.pressureMbar,0);assert.equal(r.diagnostics.oxygenMbar,0);
  assert.equal(r.diagnostics.meanMolarMass,null);assert.ok(r.diagnostics.totals.escaped>0);
  audit(r.state,r.diagnostics);
  assert.equal(stepAtmosphere(r.state,forcing).diagnostics.pressureMbar,0);
});
test('100 earth-years: source depletion, finite mineral uptake, cumulative escape and conservation',()=>{
  const origin=openAtmosphere(11.53,.007874,255.31);
  let s=origin,maxError=0;
  for(let i=0;i<36525;i++){
    const x=stepAtmosphere(s,{...forcing,weather:.95+.12*Math.sin(i*.07)});
    audit(x.state,x.diagnostics);
    assert.ok(x.diagnostics.totals.deep<=sum(s.deep)+1e-13);
    assert.ok(x.diagnostics.totals.escaped>=sum(s.escaped)-1e-13);
    assert.ok(x.state.bound.o2<=ATMOSPHERE_PARAMETERS.oxygenBindingCapacityMbarEq+1e-14);
    for(const k of keys){
      const err=Math.abs(perSpecies(x.state,k)-perSpecies(origin,k));maxError=Math.max(maxError,err);
      near(perSpecies(x.state,k),perSpecies(origin,k),2e-8);
    }
    s=x.state;
  }
  assert.ok(sum(s.deep)<1e-8);assert.ok(sum(s.escaped)>100);
  near(s.escaped.o2+s.bound.o2+s.air.o2,origin.air.o2,2e-10);
  assert.ok(maxError<2e-8);
});
