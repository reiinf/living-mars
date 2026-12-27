import {test} from 'node:test';
import assert from 'node:assert/strict';
import {K,orbit,sun,shortwave,vaporPressure,co2FrostK,localPhase,atmosphere,init,step,run,totalEnergy,totalWater,competingSublimation} from './energy.mjs';
function near(actual,want,tol=1e-10){assert.ok(Math.abs(actual-want)<=tol,`${actual} vs ${want} (±${tol})`);}
const add=a=>a.reduce((s,x)=>s+x,0);
test('equal-time orbit: Kepler annual flux, mean-Sun reference, unequal seasons and illumination sign',()=>{
 near(orbit(0).ls,0,1e-10);near(orbit(.23*K.my).normal,orbit(1.23*K.my).normal,1e-10);
 let s=0;const n=4000;
 for(let j=0;j<n;j++)s+=orbit(K.my*(j+.5)/n).normal/(4*n);
 near(s,K.s0/4/Math.sqrt(1-K.e**2),1e-9);assert.ok(s>K.s0/4);
 near(sun(0,0,false).toa,K.s0,1e-10);near(sun(K.sol/2,0,false).toa,0);
 assert.ok(orbit(K.my/4).ls<Math.PI/2);
});
test('broadband SW: returned sunlight has one destination even after 2nd+ scattering and ridge redistribution',()=>{
 for(const r of [0,.08,.2,.9])for(const t of [0,.5,1].map(f=>(1-r)*f))
  for(const a of [0,.2,.55,.99])for(const f of [0,.2,1]){
    const n=620,sh=shortwave(n,t,r,a,f),br=shortwave(n,t,r,1-a,0,sh.side);
    for(const z of [sh,br])assert.ok(Object.values(z).every(v=>v>=0));
    near(sh.skin+sh.air+sh.space+br.skin+br.air+br.space,2*n,1e-9);
  }
 assert.throws(()=>shortwave(3,.9,.3,.2));
 const z=shortwave(1,1,0,0);near(z.skin,1);near(z.air,0);near(z.space,0);
});
test('pure-phase units: J, Pa, partial versus weight pressure and solid CO2 screen',()=>{
 near(vaporPressure(273.15),611.1536,.05);near(vaporPressure(273.15,true),611.21,.06);
 near(vaporPressure(200),.16269,.0002);
 assert.throws(()=>vaporPressure(109));assert.throws(()=>vaporPressure(274));
 const a=atmosphere(.04,636);
 near(a.totalPa,636+.04*3.71/2);near(a.vaporPa+a.co2Pa,a.totalPa);assert.ok(a.vaporPa>.17&&a.vaporPa<.19);
 assert.ok(co2FrostK(630)>147&&co2FrostK(630)<149);
 assert.ok(co2FrostK(19800)>175&&co2FrostK(19800)<178);
 assert.throws(()=>co2FrostK(.001));
});
test('enthalpy and latent allocation: permit three possible phases; never pay H2O and CO2 twice',()=>{
 const cap=36000,m=2,base=cap*K.tm;
 assert.equal(localPhase(base-1000,m,cap).liquid,0);
 near(localPhase(base+K.lf*.4,m,cap).ice,1.6);near(localPhase(base+K.lf*.4,m,cap).T,K.tm);
 near(localPhase(base+m*K.lf+cap*3,m,cap).T,K.tm+3);
 for(const J of [0,20,1e5,1e6,9e6]){
  const a=competingSublimation(J,.2,1,.3,1.5);
  near(a.waterJ+a.co2J+a.leftJ,J,1e-8);
  assert.ok(a.water<=.2&&a.co2<=1&&a.leftJ>=0);
 }
 const w=competingSublimation(1e6,10,10,1,1);
 near(w.waterJ+w.co2J,1e6,1e-8);assert.ok(w.waterJ<1e6&&w.co2J<1e6);
 assert.equal(competingSublimation(1e6,0,1,2,1).water,0);
 assert.throws(()=>competingSublimation(-1,1,1,1,1));
});
test('no Sun, no geology: only radiative loss; transport cannot create energy or mass',()=>{
 const s=init({sunScale:0});let ext=0; const w=totalWater(s),Ei=totalEnergy(s);
 for(let i=0;i<80;i++){const f=step(s,300);near(f.toa,0);assert.ok(f.irSpace>0&&f.external<0);ext+=300*f.external;}
 near(totalEnergy(s)-Ei,ext,.0001);near(totalWater(s),w,1e-12);
});
test('paired closed versus exposed: same material, pressure and initial energy; independent cumulative budgets',()=>{
 const e=init(),h0=init({accessible:0}),p=init({accessible:.5});
 near(totalWater(e),totalWater(h0));near(totalWater(e),totalWater(p));
 near(totalEnergy(e),totalEnergy(h0));near(totalEnergy(e),totalEnergy(p));
 let ge=0,g0=0,allE=0;
 for(let n=0;n<2000;n++){
   const x=step(e,300),y=step(h0,300);
   ge+=x.dv.reduce((z,m)=>z+Math.abs(m),0);g0+=y.dv.reduce((z,m)=>z+Math.abs(m),0);
   allE+=x.external*300;near(x.netAbs,x.external,1e-9);near(x.sensible,x.external,1e-9);
   assert.ok(x.dv.every(Number.isFinite));assert.ok(totalWater(e)>=0);
 }
 assert.ok(ge>.01);near(g0,0);near(h0.protectedIce,.04);near(totalEnergy(e)-e.stock0,allE,.001);
 near(totalWater(e),.04,1e-12);near(totalWater(h0),.04,1e-12);
});
test('reciprocal exchange; equal patches stay equal when symmetric and seeded in the shared air',()=>{
 const s=init({lowA:.28,highA:.28,horizonDeg:0,initialWater:'vapor'});
 for(let j=0;j<800;j++){const f=step(s,300);near(f.T[0],f.T[1],1e-12);near(f.dv[0],f.dv[1],1e-14);
   near(s.patch[0].deepK,s.patch[1].deepK,1e-12);
 }
});
test('heating/cooling phase response is not inferred from optical or temperature flags alone',()=>{
 const low=init({initialWater:'vapor',T0:180}),off=init({initialWater:'vapor',T0:180,exchangeMps:0});
 const before=low.v,a=step(low,60);step(off,60);
 assert.ok(low.v<before&&a.dv.every(x=>x<0));
 for(let i=0;i<2;i++)near(low.patch[i].e-off.patch[i].e,-a.dv[i]*K.ls,1e-8);
 near(totalEnergy(low),totalEnergy(off),1e-7);
});
test('invalid phase range or high-latitude dry collapse is rejected rather than measuring fake polar ice',()=>{
 assert.throws(()=>init({pDryPa:500}));
 assert.throws(()=>run({latitude:70},{years:1}),/CO2 frost possible/);
});
test('seasonal diagnostic: dust damps extremes; temperature is not melting; coarse → fine convergence',()=>{
 const clear=run({}, {years:3,step:600}),dust=run({t:.48,r:.22,ir:.52},{years:3,step:600}),
       fine=run({}, {years:3,step:300}),finer=run({}, {years:3,step:150});
 assert.ok(clear.summary.max[0]>K.tm&&clear.summary.liqMax===0&&dust.summary.liqMax===0);
 assert.ok(dust.summary.min[0]>clear.summary.min[0]+5&&dust.summary.max[0]<clear.summary.max[0]-10);
 assert.ok(add(clear.summary.grossSub)>.25&&add(dust.summary.grossSub)<.15);
 assert.ok(add(clear.summary.grossSub)>.04*5); // turnover, not new water
 assert.ok(Math.abs(add(fine.summary.grossSub)-add(finer.summary.grossSub))/add(finer.summary.grossSub)<.009);
 assert.ok(Math.abs(fine.summary.max[0]-finer.summary.max[0])<.2);
 for(const z of [clear,dust,fine,finer]){
   assert.ok(z.maxEnergyErrorJ<.001&&z.maxWaterErrorKg<1e-11&&z.maxShortwaveErrorWm2<1e-10);
   assert.ok(z.minCo2MarginK>0);near(z.energyDeltaJ,z.externalJ,.001);
   near(z.iceEnd[0]+z.iceEnd[1]+z.vaporEnd+z.protectedIceKg,.04,1e-11);
 }
});
test('changing observation-window start cannot change the physical endpoint',()=>{
 const a=run({}, {years:.23,warmup:0,step:600}),b=run({}, {years:.23,warmup:.17,step:600});
 near(a.vaporEnd,b.vaporEnd,0);assert.deepEqual(a.iceEnd,b.iceEnd);
 assert.equal(a.endSeconds,b.endSeconds);assert.ok(b.fromSeconds-b.requestedFromSeconds>=0&&b.fromSeconds-b.requestedFromSeconds<600);
 assert.ok(a.requestedEndSeconds-a.endSeconds>=0&&a.requestedEndSeconds-a.endSeconds<600);
});
