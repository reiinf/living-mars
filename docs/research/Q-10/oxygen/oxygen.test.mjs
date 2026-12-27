import test from 'node:test';import assert from 'node:assert/strict';
import {surfaceSupport,impingementKgM2S,constantLegacyFraction,uniformTrial,exposedCrater,kgM2PerMbarEq,marsM2,apertureM2,feOPerO2} from './oxygen.mjs';
import {makeFixture} from './replay.mjs';
const eps=(a,b,t=2e-14)=>assert(Math.abs(a-b)<=Math.max(Math.abs(a),Math.abs(b),1e-300)*t,`${a} != ${b}`);
const ctx={airO2MbarEq:.006,boundO2MbarEq:0,capMbarEq:.02,pO2Pa:.8268,tempC:-63};
const tile=(area,wet=0,gd=1,gw=0)=>({areaM2:area,dry:1-wet,wet,gammaDry:gd,gammaWet:gw});
test('effusion mass units and zero forcing; independently using random one-sided velocity',()=>{
 const j=impingementKgM2S(.8268,210.15),kb=1.380649e-23,m=.0319988/6.02214076e23;
 eps(j,.8268/(kb*210.15)*Math.sqrt(8*kb*210.15/(Math.PI*m))*m/4);
 assert.equal(impingementKgM2S(0,200),0);assert.throws(()=>impingementKgM2S(-1,200));assert.throws(()=>impingementKgM2S(.5,0));
});
test('split/reorder support without promoting arithmetic average; wet and dry rates can run either way',()=>{
 const a=surfaceSupport([tile(100,.3,.4,.6)]),b=surfaceSupport([tile(75,.3,.4,.6),tile(25,.3,.4,.6)]);
 eps(a.effectiveM2,46);eps(b.effectiveM2,a.effectiveM2);assert.equal(a.assignedM2,100);
 assert.equal(surfaceSupport([{areaM2:100,dry:0,wet:0,gammaDry:1,gammaWet:1}]).effectiveM2,0);
 assert(surfaceSupport([tile(1),tile(1),tile(1)]).effectivePlanetFraction<3e-14);
 assert.throws(()=>surfaceSupport([{...tile(30),dry:1,wet:1}]));
 assert.throws(()=>surfaceSupport([tile(marsM2),tile(marsM2)]));assert.throws(()=>surfaceSupport([tile(20,0,-1)]));
});
test('known finite oxygen and Fe(II) equivalents bound uptake, no extra sinks',()=>{
 const capped=exposedCrater(1,450),cumulative=450*apertureM2/marsM2/feOPerO2/kgM2PerMbarEq;
 let air=ctx.airO2MbarEq,bound=0;for(let i=0;i<2000;i++){
  const u=capped({...ctx,airO2MbarEq:air,boundO2MbarEq:bound,pO2Pa:ctx.pO2Pa*air/ctx.airO2MbarEq});
  assert(u>=0&&u<=air);air-=u;bound+=u;
 }eps(bound,cumulative);eps(air+bound,ctx.airO2MbarEq);
 assert.equal(exposedCrater(1,0)(ctx),0);assert.equal(exposedCrater(1)({...ctx,airO2MbarEq:0,pO2Pa:0}),0);
 assert.equal(exposedCrater(1)({...ctx,boundO2MbarEq:.02}),0);assert.equal(exposedCrater(0)(ctx),0);
 assert.equal(exposedCrater(1)({...ctx,seconds:0}),0);
 assert.throws(()=>exposedCrater(1,-.01));
});
test('every positive uptake sits below the gross flux and accessible stock',()=>{
 for(const a of [1,100,apertureM2,marsM2])for(const gd of [0,.001,.1,1]){
  const calculate=uniformTrial({support:[tile(a,.3,gd,gd)]}),u=calculate(ctx);
  const ceiling=impingementKgM2S(ctx.pO2Pa,ctx.tempC+273.15)*86400*a/marsM2*gd/kgM2PerMbarEq;
  assert(u>=0&&u<=ceiling*(1+1e-14)&&u<=ctx.airO2MbarEq&&u<=ctx.capMbarEq);
 }
});
test('time subdivision of the gas-limited envelope at fixed composition and temperature',()=>{
 const v=exposedCrater();const u1=v(ctx),uHalf=v({...ctx,seconds:43200});
 const second=v({...ctx,seconds:43200,boundO2MbarEq:uHalf,airO2MbarEq:ctx.airO2MbarEq-uHalf,pO2Pa:ctx.pO2Pa*(1-uHalf/ctx.airO2MbarEq)});
 eps(u1,uHalf+second);
});
test('no change in incumbent first-step rate; full-capacity and no-contact controls',()=>{
 assert.equal(constantLegacyFraction(.015)(ctx),.015*ctx.airO2MbarEq);
 assert.equal(constantLegacyFraction(.015)({...ctx,boundO2MbarEq:.02}),0);assert.equal(constantLegacyFraction(0)(ctx),0);
 // Unrelated changes to observed columns cannot change a reference global coefficient.
 assert.equal(constantLegacyFraction(.015)({...ctx,sites:[{water:1}]}),constantLegacyFraction(.015)({...ctx,sites:Array(100).fill({water:0})}));
});
test('pinned canonical copy, first-step continuity, 200-d independent unchanged public replay and control divergence',async()=>{
 const f=await makeFixture();try{
  const canonical=f.untouched(),it=f.world().ticks(200),p=f.world(constantLegacyFraction(.015)).ticks(200),z=f.world(constantLegacyFraction(0)).ticks(200);
  let seed,first=null;
  for(const s of it){
   const t=p.next().value,n=z.next().value;
   if(s.day===0){seed=s.gasState.air.o2;assert.deepEqual(t,s);}
   if(s.day<=1)assert.deepEqual(t,s);
   if(first===null&&t.gasState.air.o2!==s.gasState.air.o2)first=s.day;
   if([0,1,69,70,75,200].includes(s.day)){
    const c=canonical.sample(canonical.epoch+s.day*86400000);assert.deepEqual(s.gasState,c.atmosphere.state);assert.equal(c.temp,s.temp);
   }
   assert.equal(n.gasState.air.o2,seed);assert.equal(n.gasState.bound.o2,0);
  }
  assert(first>69&&first<=80);
 }finally{f.close();}
});

