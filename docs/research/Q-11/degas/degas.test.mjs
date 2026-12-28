import test from 'node:test';import assert from 'node:assert/strict';import {createDegas,legacyTransfer,geometryBounds,ambientExit,RS,G,KG_PER_MBAR,AREA,CRATER_AREA,DAY} from './degas.mjs';import {makeFixture} from './replay.mjs';
function close(x,y,tol=1e-11){assert(Math.abs(x-y)<=Math.max(1e-20,Math.abs(y)*tol),`${x} ≠ ${y}`);}
const start={deepTotal:260,initialGasMbarEq:260,oldPressure:6.36,volatiles:1,weather:1};
test('dimensions, direct mass flux, pressure depleted proportionally to finite stock',()=>{
 const o=createDegas({pressurePa:1e6,conductanceM3:1e-4});
 close(o.openingRateKgS(start),1e-4*((1e6)**2-636**2)/(2*1.5e-5*RS*300));
 const half={...start,deepTotal:130};
 close(o.openingRateKgS(half),1e-4*((5e5)**2-636**2)/(2*1.5e-5*RS*300));
});
test('no driving pressure, empty source, sealed path, no impact, no interval',()=>{
 const o=createDegas({pressurePa:1e5,conductanceM3:.001});
 for(const v of [{...start,oldPressure:1000},{...start,oldPressure:1001},{...start,deepTotal:0},{...start,volatiles:0},{...start,seconds:0}])assert.equal(o.step(v),0);
 assert.equal(createDegas({pressurePa:1e5,conductanceM3:0}).step(start),0);
 assert.throws(()=>createDegas({pressurePa:0,conductanceM3:0}));assert.throws(()=>o.step({...start,deepTotal:261}));
 assert.throws(()=>createDegas({pressurePa:1e6,conductanceM3:-1}));
});
test('finite exact transfer closes both sides of counter-pressure without crossing equilibrium',()=>{
 const o=createDegas({pressurePa:19800,conductanceM3:10});
 let moved=o.step({...start,seconds:1e14});
 const k=19800/260,xEq=(19800-636)/(k+100);
 close(moved,xEq);
 assert(moved>0&&moved<260);close(k*(260-moved),(6.36+moved)*100);
 assert(o.step({...start,seconds:1})<o.step({...start,seconds:10}));
});
test('step subdivision same physical elapsed seconds, never calendar ×30',()=>{
 const o=createDegas({pressurePa:1e6,conductanceM3:.01}),whole=o.step(start),half=o.step({...start,seconds:DAY/2}),next=o.step({...start,seconds:DAY/2,deepTotal:260-half,oldPressure:6.36+half});
 close(whole,half+next);
});
test('exact solution checked against independent midpoint integration',()=>{
 const P=1e6,C=.01,T=300,mu=1.5e-5,k=P/260/100;const o=createDegas({pressurePa:P,conductanceM3:C,tempK:T,viscosityPaS:mu});
 const f=x=>C*((P-P*x/260)**2-(636+100*x)**2)/(2*mu*RS*T*KG_PER_MBAR),N=20000,dt=DAY/N;
 let x=0;for(let i=0;i<N;i++)x+=dt*f(x+dt*f(x)/2);
 close(o.step(start),x,2e-10);
});
test('hydrostatic head case stops at hydrostatic equilibrium, sign and scale',()=>{
 const rise=20000,P=1e6,C=1e-4,o=createDegas({pressurePa:P,conductanceM3:C,riseM:rise});
 const factor=Math.exp(-G*rise/(RS*300));close(o.hydroFactor,factor);
 assert.equal(o.step({...start,oldPressure:P*factor/100*(1+1e-12)}),0);
 assert(o.step(start)<createDegas({pressurePa:P,conductanceM3:C}).step(start));
});
test('finite source volume and local-mouth diagnostic do not set global surface',()=>{
 const M=260*KG_PER_MBAR,v=geometryBounds({massKg:M,pressurePa:1e6});
 close(v.voidM3,M*RS*300/1e6);close(v.globallyEquivalentPorousThicknessM,v.bulkM3/AREA);
 close(v.porousThicknessUnderFootprintM*CRATER_AREA,v.bulkM3);
 const speed=ambientExit({rateKgS:1e9,pressurePa:636});
 close(speed.exitSpeedMS*CRATER_AREA*speed.densityKgM3,1e9);
});
test('untouched VIII and legacy operator, all inactive controls keep genesis stocks',async()=>{
 const f=await makeFixture();try{
  const a=f.world(),b=f.world({trial:legacyTransfer}),sealed=f.world({trial:()=>0}),neither=f.world({heat:0,volatiles:0});
  const reference=f.reference(),e=reference.epoch;
  const B=b.ticks(365),Z=sealed.ticks(365),N=neither.ticks(365);
  for(const s of a.ticks(365)){
   const t=B.next().value,z=Z.next().value,n=N.next().value;
   assert.deepEqual(t,s);close(z.geology.gas,260);close(n.geology.gas,260);assert.deepEqual(z.gasState.deep,n.gasState.deep);assert.equal(n.geology.heat,600);
   assert.equal(s.sites[0].life,0);if([0,1,365].includes(s.day)){
     const q=reference.sample(e+s.day*DAY*1000);assert.equal(q.pressure,s.pressure);assert.equal(q.temp,s.temp);assert.deepEqual(q.atmosphere.state,s.gasState);
   }
  }
 }finally{f.close();}
});
