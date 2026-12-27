// node run.mjs [horizon-in-model-Earth-days] > results.json
import assert from 'node:assert/strict';import {readFileSync as read} from 'node:fs';
import {KG_MBAR,AREA,DT,sourceScreen,areaReceipt,phaseLedger,endpoint,composition} from './audit.mjs';
import {createWorld,DAY,runBranch,hash,spec} from './replay.mjs';
const pins=JSON.parse(read(new URL('./frozen-0918.json',import.meta.url)));for(const [p,h] of Object.entries(pins))assert.equal(hash(p),h,'frozen baseline changed: '+p);
const horizon=Number(process.argv[2]||36525);const w=createWorld(spec),at=[...new Set([0,1,7,45,65,68,70,75,100,266,277,365,687,1585,2748,3652,horizon].filter(d=>d<=horizon))].sort((a,b)=>a-b);
const opts={horizon,at};const branches=[
 runBranch('VII-fixed-drive',opts),runBranch('fixed-dry-uptake',{...opts,globalDry:true}),runBranch('dry-CO2-target-only',{...opts,co2Curve:true}),runBranch('combined-narrow-VIII',{...opts,globalDry:true,co2Curve:true}),runBranch('combined-no-impact',{...opts,globalDry:true,co2Curve:true,impact:false}),runBranch('closed-gas-isothermal',{...opts,exponent:1}),
 runBranch('closed-gas-adiabatic-example',{...opts,exponent:1.3}),
 runBranch('no-impact-heat-and-gas-locked',{...opts,impact:false})
];
const baseline=branches[0],none=branches.at(-1),start=w.sample(w.epoch),
  first=w.sample(w.epoch+DAY);const toler=(a,b,t,msg)=>assert(Math.abs(a-b)<t,msg+' '+String(a)+' vs '+String(b));
const archived=a=>{const x=w.sample(w.epoch+a*DAY);return{age:x.age,p:x.pressure,T:x.temp,
 gas:x.atmosphere.state.deep,wet:x.sites.map(s=>s.water),notes:x.notes.map(n=>[n.day,n.key])};};
const before=archived(.25);let worstBaseline=0;
for(const r of baseline.rows){const x=w.sample(w.epoch+r.age*DAY);
 const errors=[Math.abs(x.temp-r.tempC),Math.abs(x.pressure-r.pMbar),
   Math.abs(x.geology.gas-r.deepQ),Math.abs(x.oxygenMbar-r.pO2),
   ...x.hydrology.sites.map((c,i)=>Math.abs(c.liquid-r.liquidKgM2[i]))];worstBaseline=Math.max(worstBaseline,...errors);
 assert(x.notes.every(n=>n.day<=r.age),'future journal entry');}
assert.deepEqual(archived(.25),before);const early=w.sample(w.epoch+.25*DAY);
toler(early.geology.gas,start.geology.gas+.25*(first.geology.gas-start.geology.gas),1e-10,'fractional history');
toler(early.temp,start.temp+.25*(first.temp-start.temp),1e-10,'fractional T');
assert(worstBaseline<1e-9,'rolling control differed from real VII');
for(const b of branches){const z=b.stats;assert(z.maxSpeciesResidualMbarEq<1e-8&&z.maxDryMassResidualMbarEq<1e-8);
 assert(z.maxLocalWaterResidualKgM2<1e-9&&z.maxAirPartialResidualMbar<1e-9&&z.maxCumulativeHeatResidualDegreeEq<1e-8&&z.noNewLife&&z.minStock>=0);
 if(b.impact)toler(b.firstDayReleased,baseline.firstDayReleased,1e-10,'equal initial drive');
}
assert.equal(none.firstDayReleased,0);assert.equal(none.rows.at(-1).heatDegreeEq,600);toler(none.rows.at(-1).deepQ,260,1e-10,'no-impact deep');
const screen=sourceScreen(baseline.firstDayReleased,start.atmosphere.state.deep);
const allKG=start.hydrology.sites.reduce((v,s)=>v+s.ice+s.vapor+s.liquid,0);const phase={initialKg:{co2:3,h2o:1},requestedKg:{co2:3,h2o:1},availableJ:1e6};
const audit={baseRevision:'c501226ec24ef4325d27e4b5ef11c6314d1b44ea',timeUnitSeconds:DT,kgPerGlobalMbar:KG_MBAR,
 planetAreaM2:AREA,thresholdInterpretation:screen,localIceVaporBound:areaReceipt(allKG,3),
 mixedWetBudgetExample: {co2First:phaseLedger({...phase,order:['co2','h2o']}),waterFirst:phaseLedger({...phase,order:['h2o','co2']})},
 validation:{worstAbsoluteExactVsRollingAtCheckpoints:worstBaseline,earlyFrameStableAfterLateQueries:true,
 censoredFuture:'integer closing snapshots; local wetting recorded only after complete step. Roll-forward is an offline scenario, not an actual milestone.'},
 idealDryNoSinkEndpoints:[0,1,1.3].map(x=>({exponent:x,equilibriumPressureMbar:endpoint(6.36,260,x)})),branches};
console.log(JSON.stringify(audit,null,2));
