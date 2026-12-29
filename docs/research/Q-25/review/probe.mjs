// Independent fixtures plus independent retrieval of canonical columns; no solver internals.
// node probe.mjs /path/to/IX /path/to/Q25/solver/cycle.mjs > probes.ndjson
import {resolve,dirname,join} from 'node:path';import {pathToFileURL} from 'node:url';
import {readFileSync} from 'node:fs';import assert from 'node:assert/strict';
const repo=resolve(process.argv[2]||'mars-q24-release'), kernel=resolve(process.argv[3]||'q25-solver/docs/research/Q-25/solver/cycle.mjs');
const imp=p=>import(pathToFileURL(p)); const {runCycle}=await imp(kernel), {solve}=await imp(join(repo,'docs/research/Q-24/solver/finite-carbon.mjs')), {warmConstants}=await imp(join(repo,'docs/research/Q-24/solver/empirical.mjs'));
const deps={solve,warmConstants}, mw=.01801528;let count=0;
function makeRow(age,W,T,m,gas=4,other=2,pressure=.2,vap=.02){return {age,groundC:T,saltMolal:m,packet:{waterKg:W,pressureAtm:pressure,gasCO2Mol:gas,nonCO2DryMol:other,waterVaporMol:vap,dissolvedSaltKg:W*(m??0)*.05844,drySaltKg:0}};}
function record(id,rows,options){const before=JSON.stringify(rows),actual=runCycle(rows,options,deps);assert.equal(JSON.stringify(rows),before,'input mutated '+id);assert.deepEqual(actual,runCycle(rows,options,deps)); let opts={...options};if(opts.exposurePerDay===Infinity)opts.exposurePerDay='eq';console.log(JSON.stringify({id,rows,options:opts,actual}));count++;return actual;}
const route=[makeRow(0,8,-2,1.1,3.8,2),makeRow(1,6,-3,1.5),makeRow(1.1,2,-10,2.4),makeRow(1.25,1e-7,-21.2,5.2),makeRow(1.5,0,-22,null),makeRow(2,1,-17,4.0),makeRow(3,3,-4,1.5),makeRow(4,8,2,.256),makeRow(4.5,8,2,.256),makeRow(5,2,-5,2.2),makeRow(5.5,0,-22,null)];
for(const retention of [0,.333,1])for(const loss of ['closure','pro-rata'])for(const reaccess of ['warm','none'])for(const selectiveVent of [0,1]) {
 const opts={initialWetMol:.2,exposurePerDay:0,loss,retention,reaccess,selectiveVent};const a=record(`analytic-${count}`,route,opts);
 let cold=(loss==='closure'? .2:.2*6/8);assert(Math.abs(a[1].unresolvedWetMol-cold)<1e-14);assert.equal(a[3].phase,'trace');assert.equal(a[4].unresolvedWetMol,0);assert(Math.abs(a[4].unresolvedNonliquidMol-.2*retention)<1e-14);assert(Math.abs(a[4].exportedCO2Mol-.2*(1-retention)*selectiveVent)<1e-14);assert.equal(a[6].unresolvedWetMol,0);assert(Math.abs(a[7].activeDICMol-(reaccess==='warm'?.2*retention:0))<1e-14);
 const shifted=route.map((z,i)=>i?{...z,packet:{...z.packet,gasCO2Mol:99+i,nonCO2DryMol:10*i}}:z);assert.deepEqual(a,runCycle(shifted,opts,deps),'native gas refilled');
}
// Unit-test endpoint exact 1mg cutoff vs trace; m=.05 gap, −0.01 and exact 50.
const edge=[makeRow(0,0,-50,null),makeRow(.1,1e-7,1,1),makeRow(.2,1e-6,1,1),makeRow(.4,1,10,.05),makeRow(.5,1,-.01,1),makeRow(.6,1,50,3),makeRow(.8,8,50.00001,3),makeRow(.9,0,20,null)];record('edge-domains',edge,{exposurePerDay:Infinity,retention:.5});
// Closed unchanged warm exposure: full equilibrium and exact semigroup, no vent.
const constRow=makeRow(0,4,10,.4,.7,1,.2),warm=[constRow,...[.25,.5,1,2,4,8].map(age=>({...constRow,age}))];const x=record('warm-semi',warm,{exposurePerDay:.7}),y=record('warm-semi-single',[constRow,{...constRow,age:8}],{exposurePerDay:.7});assert(Math.abs(x.at(-1).activeDICMol-y.at(-1).activeDICMol)<1e-12);
// Random deterministic valid input; C concentrations not intended as measured samples.
let rng=0x5EEDACE; const rand=()=>{rng=(1664525*rng+1013904223)>>>0;return rng/4294967296;};const choose=a=>a[Math.floor(rand()*a.length)];
for(let n=0;n<60;n++){const rows=[];let age=0;for(let i=0;i<18;i++){let W=choose([0,1e-8,1e-6,.1,1,8,30]),T=choose([-30,-12,-.1,0,3,20,50,55]),m=W===0?null:choose([0,.05,.1,.3,1,2,3,4,5]);let R=makeRow(age,W,T,m,choose([0,.003,.5,2,33]),2+rand()*2,.012+rand()*.28,.01+rand()*.2);rows.push(R);age+=choose([.125,.25,.5,1,2]);}
 const options={retention:choose([0,.17,.5,.9,1]),selectiveVent:choose([0,.23,1]),loss:choose(['closure','pro-rata']),reaccess:choose(['warm','none']),exposurePerDay:choose([0,.04,.3,5,Infinity]),initialWetMol:rows[0].packet.waterKg>0?Math.min(rows[0].packet.gasCO2Mol*.5,.05):0,initialNonliquidMol:0};rows[0].packet.gasCO2Mol-=options.initialWetMol;record('random-'+n,rows,options);
}
// Actual native forcing: independent mapping from IX API; later gas composition deliberately unbound.
const spec=JSON.parse(readFileSync(join(repo,'data/world.json'))), {createWorld,DAY}=await imp(join(repo,'src/world.js')),{HYDROLOGY_SITES}=await imp(join(repo,'src/hydrology.js'));const world=createWorld(spec),samples={};
for(let age=0;age<=1450;age++){let s=world.sample(world.epoch+age*DAY);for(let i=0;i<3;i++){let h=s.hydrology.sites[i],g=s.geochemistry.sites[i],dry=HYDROLOGY_SITES[g.siteId].dryGasMolM2,pC=g.gasPartialsMbar.co2;let nativeCO2=dry*pC/g.gasDryPressureMbar,p=g.localPressureMbar/1013.25;
 let r={age,groundC:h.groundTempC,saltMolal:g.saltMolKgWater,packet:{waterKg:h.liquid,pressureAtm:p,gasCO2Mol:nativeCO2,nonCO2DryMol:dry-nativeCO2,waterVaporMol:h.vapor/mw,dissolvedSaltKg:g.dissolvedSaltKgM2,drySaltKg:g.undissolvedSaltKgM2}};assert(Math.abs(pC-1013.25*p*nativeCO2/(dry+h.vapor/mw))<1e-9);(samples[g.siteId]??=[]).push(r);}}
for(const [id,rows] of Object.entries(samples)){record('native-'+id,rows,{loss:'pro-rata',retention:.37,selectiveVent:.43,reaccess:'warm',exposurePerDay:.04});}
