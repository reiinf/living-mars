import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync as read} from 'node:fs';
import {KG_MBAR,AREA,DT,composition,sourceScreen,drivingMbar,gateFactor,endpoint,phaseLedger,areaReceipt,co2FrostFromMbar} from './audit.mjs';
test('Q is gravitational weight, not mole fraction; water cannot inherit dry species p',()=>{
 const a=composition({co2:6,n2:.3,o2:.01}),b=composition({co2:6,n2:.3,o2:.01,h2o:.01});
 assert(Math.abs(Object.values(a.partials).reduce((s,x)=>s+x)-6.31)<1e-12);
 assert(b.partials.h2o>.01&&b.partials.co2<a.partials.co2);assert(Math.abs(b.massKg-a.massKg-KG_MBAR*.01)<16);
 const r=areaReceipt(34,3);assert(Math.abs(r.ifNaivelyExtrapolatedGlobalMbar/r.ifAllAtmosphericGlobalMbar-AREA/3)<1);
});
test('start-day discharge rules out a literal 198 mbar gas-only vent no bigger than the crater, not all geology',()=>{
 const s=sourceScreen(1.2195829022429907,{co2:.92,n2:.06,ar:.018,co:.002});
 assert(s.sourceCO2FrostK>175&&s.sourceCO2FrostK<176);
 assert(s.largestAllowedTemperatureForFootprintK<5&&s.optimisticMinimumAreaKm2>690);
 assert.throws(()=>co2FrostFromMbar(10000));assert.throws(()=>sourceScreen(0,{co2:1}));
});
test('competing phase fluxes cannot spend the same joule twice',()=>{const p={initialKg:{co2:3,h2o:1},requestedKg:{co2:3,h2o:1},availableJ:1e6},ls={co2:590000,h2o:2834000};
 for(const order of [['h2o','co2'],['co2','h2o']])for(const E of [0,1e6,1e8]){
 const z=phaseLedger({...p,availableJ:E,order});assert(Math.abs(z.usedJ+z.unusedJ-E)<1e-6);
 for(const k of order)assert(Math.abs(z.movedKg[k]+z.remainingKg[k]-p.initialKg[k])<1e-12);
 assert(Math.abs(z.airWeightGainMbar*KG_MBAR-z.movedKg.co2-z.movedKg.h2o)<1e-12);
 }assert(Math.abs(phaseLedger({...p,order:['co2','h2o']}).movedKg.co2-1e6/ls.co2)<1e-10);
 assert.throws(()=>phaseLedger({...p,order:['co2','co2']}));
});
test('closed pressure alternatives coincide at genesis then separate without creating mass; no release against pressure',()=>{
 assert.equal(drivingMbar(260,260,1.3),198);assert.equal(gateFactor(115,100),0);
 const iso=endpoint(6.36,260,1);assert(Math.abs(iso-(6.36+(198-6.36)/(1+198/260)))<1e-11);
 assert(endpoint(6.36,260,1.3)<iso&&iso<endpoint(6.36,260,0));
});
test('saved 2×2 was compared to frozen VII, mass and local water do not depend on reservoir framing',()=>{
 const r=JSON.parse(read(new URL('./results.json',import.meta.url)));assert.equal(DT,86400);
 assert.equal(r.timeUnitSeconds,86400);assert(r.validation.worstAbsoluteExactVsRollingAtCheckpoints<1e-9);
 const by=Object.fromEntries(r.branches.map(b=>[b.name,b]));const v7=by['VII-fixed-drive'],v8=by['combined-narrow-VIII'];
 for(const b of r.branches){assert(b.stats.minStock>=0&&b.stats.noNewLife&&b.stats.maxSpeciesResidualMbarEq<1e-8);
 assert(b.stats.maxCumulativeHeatResidualDegreeEq<1e-8&&b.stats.maxLocalWaterResidualKgM2<1e-9);}
 assert(v8.rows.at(-1).tempC-v7.rows.at(-1).tempC>5);assert.equal(v7.stats.heatDrainedDay,v8.stats.heatDrainedDay);
 assert(Math.abs(v8.rows.at(-1).pMbar-v7.rows.at(-1).pMbar)<1e-8);
});
