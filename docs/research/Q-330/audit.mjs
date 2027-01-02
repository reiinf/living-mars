#!/usr/bin/env node
// Q330: canonical read-only IX attribution and source domain audit. No climate edits,
// no radiative target replacement, no external benchmark OLR reconstruction.
import fs from 'node:fs'; import path from 'node:path'; import {pathToFileURL,fileURLToPath} from 'node:url';
import {createHash} from 'node:crypto'; import assert from 'node:assert/strict';
import {gunzipSync} from 'node:zlib'; import {execFileSync} from 'node:child_process';
const base=path.resolve(process.argv[2]||process.cwd()),cache=process.argv[3]&&path.resolve(process.argv[3]),here=path.dirname(fileURLToPath(import.meta.url));
const sha=b=>createHash('sha256').update(b).digest('hex'),read=p=>fs.readFileSync(path.join(base,p)),load=p=>JSON.parse(read(p));
assert.equal(sha(fs.readFileSync(path.join(here,'PROTOCOL.md'))),'669bc11a7f2ff344e956b1ed4989ed7b40432694988a8e8c381332323b6ba478');
const index=load('data/checkpoints/index.json'), pins={};
for(const [p,h] of [...index.engineFiles,['data/world.json',index.worldSha256],['data/observation-clock.json',index.clockSha256]]) {
  assert.equal(sha(read(p)),h);pins[p]=h;
}
for(const [p,h] of [['src/co2-response.js','40c319b78af54cab5c31e61fb074ec1dada9bf3e01fa19a0cd21d7eb1be06d6c'],['src/airclimate.js','42dc94fd3539918bf2dbc9ad82d92203a5162c6eadc1d88b0571c03aa4aa4157']])assert.equal(pins[p],h);
const {createWorld,DAY,SITES}=await import(pathToFileURL(path.join(base,'src/world.js')));
const {createObservationClock}=await import(pathToFileURL(path.join(base,'src/observation-clock.js')));
const {narrowCO2Target,CO2_TARGET_REFERENCE_MBAR}=await import(pathToFileURL(path.join(base,'src/co2-response.js')));
const spec=load('data/world.json'),clock=load('data/observation-clock.json'),w=createWorld(spec),time=createObservationClock(w.epoch,clock);
assert.equal(spec.chapters[0].engine,'climate-v9');assert.equal(spec.chapters.length,1);
const UTC='2027-01-02T12:20:00.000Z',utc=Date.parse(UTC),modelMs=time.modelAtUtc(utc),frame=w.sample(modelMs),sig=5.670374419e-8,A=586.2*.75/4;
function near(a,b,t,label){assert(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=t,`${label}: ${a} vs ${b}`);}
const eq=p=>(A*(1+.75*.004*(100*p)**.4551)/sig)**.25;
function record(s){
 const co=s.atmosphere.diagnostics.species.co2, pp=s.daily.greenhouseCO2Mbar,cl=Math.max(6,Math.min(100,pp)),k=.012*s.daily.weather;
 // Pure arithmetic split of the already existing returned value, not alternative physics.
 const inFitK=narrowCO2Target(cl),tailK=.017*(pp-cl),targetK=narrowCO2Target(pp);
 near(inFitK+tailK,targetK,1e-12,'split');near(targetK*k,s.daily.greenhouse,1e-14,'greenhouse daily');
 near(s.daily.heat+s.daily.greenhouse+s.daily.cooling,s.daily.temperature,1e-12,'daily temperature ledger');
 near(co.partialMbar,s.pressure*co.moleFraction,1e-9,'partial pressure not equivalent weight');
 return {modelAge:s.age,displayDay:s.day+1,temperatureC:s.temp,temperatureK:s.temp+273.15,pressureMbar:s.pressure,
   CO2PartialMbar:co.partialMbar,CO2MoleFraction:co.moleFraction,CO2WeightMbarEq:co.weightMbarEq,meanMolarMassGmol:s.atmosphere.diagnostics.meanMolarMass,
   dailyOpeningAge:s.daily.day,followingWholeStep:{weather:s.daily.weather,k,greenhouseInputCO2Mbar:pp,clippedCO2Mbar:cl,fitTargetK:inFitK,fallbackTargetK:tailK,fullTargetK:targetK,
    fitDailyK:k*inFitK,fallbackDailyK:k*tailK,greenhouseDailyK:s.daily.greenhouse,geologicalHeatDailyK:s.daily.heat,relaxationCoolingDailyK:s.daily.cooling,netDeltaTemperatureK:s.daily.temperature,
    nextPressureMbar:s.daily.pressureAfter,nextTemperatureC:s.daily.tempAfter}};
}
const cur=record(frame),past=[],days=[];
for(let d=0;d<=Math.floor(frame.age);d++) {
 const s=w.sample(w.epoch+d*DAY);
 const r=record(s);days.push([d,r.CO2PartialMbar,r.followingWholeStep.greenhouseInputCO2Mbar]);
 if([0,32,100,150,178,224,233].includes(d))past.push(r);
}
const firstTail=days.find(x=>x[2]>100),firstObserved=days.find(x=>x[1]>100),history={
  firstAbove100DailyEndpointInput: {openingAge:firstTail[0],openingCO2Mbar:firstTail[1],followingEndpointCO2Mbar:firstTail[2]},
  firstAbove100StoredIntegerDay: {age:firstObserved[0],partialMbar:firstObserved[1]},historySamplesCount:days.length,
  lowFallbackDailyCount:days.filter(x=>x[2]<6).length,highFallbackDailyCount:days.filter(x=>x[2]>100).length,
  fixedHistoryHighFallbackCountIncludesCurrentDayNextEndpoint:true
};
const water=frame.hydrology.sites.map((v,j)=>{const a=v.diagnostics;return{id:SITES[j].id,localPressureMbar:a.localPressureMbar,localAirTemperatureC:a.localTempC,groundTempC:v.groundTempC,
  liquidusC:a.meltPointC,groundMinusLiquidusK:v.groundTempC-a.meltPointC,iceKgM2:v.ice,liquidKgM2:v.liquid,vaporKgM2:v.vapor,poreRetainedKgM2:a.poreRetainedKgM2,exposedLiquidKgM2:a.exposedLiquidKgM2,waterActivity:a.waterActivity};});
const opacityPath='docs/research/Q-13/energy/opacity.json',opJS='docs/research/Q-13/energy/non-gray.mjs';
assert.equal(sha(read(opJS)),'36ad6efd3e296d83e0eaee3a75b122091986ee19472c808d3e73f74a2930e43c');
assert.equal(sha(read(opacityPath)),'b0f6532a80606f118468a0fd04efe8e754f3c9015f0757e5978f059fac64b9f1');
const tab=load(opacityPath), pp=tab.pressureMbar,tt=tab.temperatureK;assert.deepEqual([pp[0],pp.at(-1),tt[0],tt.at(-1)],[.2,200,120,320]);
const widthMultiplier=(cur.CO2MoleFraction+(1-cur.CO2MoleFraction)*.75)/(.95+.05*.75);
const optics=[{id:'global-reference',pressureMbar:cur.pressureMbar},...water.map(v=>({id:v.id,pressureMbar:v.localPressureMbar}))].map(({id,pressureMbar:p})=>{
 const q=p*widthMultiplier;
 return {id,actualTotalPressureMbar:p,conditionalLocalCO2PartialMbar:p*cur.CO2MoleFraction,oneSlabMidlayerEffectivePressureMbar:q/2,nearBottomEffectivePressureMbar:q,
   conditionalContinuousColumnMassFractionAboveTable:Math.max(0,1-200/q),conditionalContinuousColumnMassFractionBelowTable:Math.min(1,.2/q)};
});
const kLo=.012*.84,kHi=.012*1.08,sensitivity=[];
for(const absTargetK of [5,10])for(const daysModel of [1,30,100])
 sensitivity.push({constantAbsoluteTargetBiasK:absTargetK,wholeModelEarthDays:daysModel,absoluteResponseLowerK:absTargetK*(1-(1-kLo)**daysModel),absoluteResponseUpperK:absTargetK*(1-(1-kHi)**daysModel)});
const attribution={fallbackPercentOfFullGreenhouse:100*cur.followingWholeStep.fallbackDailyK/cur.followingWholeStep.greenhouseDailyK,
 fallbackPercentOfTotalPositiveTemperatureTerms:100*cur.followingWholeStep.fallbackDailyK/(cur.followingWholeStep.greenhouseDailyK+cur.followingWholeStep.geologicalHeatDailyK),
 greenhousePercentOfTotalPositiveTemperatureTerms:100*cur.followingWholeStep.greenhouseDailyK/(cur.followingWholeStep.greenhouseDailyK+cur.followingWholeStep.geologicalHeatDailyK),
 lowBoundEqK:eq(6),referenceEqK:eq(CO2_TARGET_REFERENCE_MBAR),upperBoundEqK:eq(100),slopeFallbackKPerMbar:.017,fixedAbsorbedWm2:A};
if(process.argv[3]==='--canonical-only'){
 const previous=JSON.parse(fs.readFileSync(path.join(here,'results.json'),'utf8'));
 function numericMatch(a,b,label){
   if(typeof a==='number'&&typeof b==='number')near(a,b,1e-10*Math.max(1,Math.abs(b)),label);
   else if(a!==null&&b!==null&&typeof a==='object'&&typeof b==='object'){
     assert.deepEqual(Object.keys(a),Object.keys(b),label);for(const n of Object.keys(a))numericMatch(a[n],b[n],label+'/'+n);
   }else assert.equal(a,b,label);
 }
 for(const [k,v] of Object.entries({actualIX:cur,history,historicalAnchorRows:past,temperatureTermAttribution:attribution,waterSites:water,analyticTargetSensitivity:sensitivity}))numericMatch(v,previous[k],k);
 console.log(JSON.stringify({scope:'canonical replay of saved values only, no current verification of historical public bytes',actualIX:cur,history,temperatureTermAttribution:attribution,waterSites:water,analyticTargetSensitivity:sensitivity,opacityDomain:optics},null,2));
 process.exit(0);
}
const root='https://reiinf.github.io/living-mars/docs/research/Q-295/',edition='ed-8ebc9c7e2c64621e67c4155853fbe0b8a6547edde98a06019b9573888fd0dd6f',checks={};
function remote(url,name,want,size){
 const b=cache?fs.readFileSync(path.join(cache,name)):execFileSync('curl',['--silent','--show-error','--fail','--max-time','25',url],{maxBuffer:2000000});
 if(size!==undefined)assert.equal(b.length,size);assert.equal(sha(b),want);checks[name]={url,sha256:want,bytes:b.length};return b;
}
const r=JSON.parse(remote(root+edition+'/release.json','release.json',edition.slice(3)));assert.equal(r.sourceCommit,'d0d69fdc98b8754d75d18a59c2b79b0d09dca9a2');
assert.equal(r.generatedUtc,UTC);
const pin=r.files.find(v=>v.path==='src/transport-pin.mjs');
const tr=JSON.parse(remote(root+edition+'/'+pin.path,'transport-pin.mjs',pin.sha256,pin.bytes).toString('utf8').match(/^export const TRANSPORT=Object\.freeze\((\{.*\})\);?\s*$/s)[1]);
assert.equal(tr.identity,r.identity);assert.equal(tr.projectedRowsSha256,r.projectedRowsSha256);
const boot=JSON.parse(gunzipSync(remote(root+'pool/'+tr.boot.file,'boot.bin',tr.boot.sha256,tr.boot.bytes)));
assert.equal(boot.meta.identitySha256,r.identity);assert.equal(boot.meta.sourceCommit,r.sourceCommit);
const p=tr.groups.find(v=>v.firstModel<=modelMs&&v.lastModel>=modelMs);assert(p);
const raw=gunzipSync(remote(root+'pool/'+p.file,'group.bin',p.sha256,p.bytes));
assert.equal(raw.length,p.rawBytes);
const codecPath='docs/research/Q-281/graph-codec.mjs', {decodeFragment}=await import(pathToFileURL(path.join(base,codecPath)));
const graph=decodeFragment(raw,boot.shapes,p),f=graph.frames.find(v=>v[0]===modelMs);assert(f);assert.equal(f[1],utc);
const memo=new Map();function node(i){if(memo.has(i))return memo.get(i);const a=graph.nodes[i],obj=a[0]===-1?[]:Object.create(null);memo.set(i,obj);const unpack=x=>Array.isArray(x)?node(x[0]):x;if(a[0]===-1)a.slice(1).forEach(z=>obj.push(unpack(z)));else for(let j=1;j<a.length;j++)obj[graph.shapes[a[0]][j-1]]=unpack(a[j]);return obj;}
const row=node(f[2]),pub=record(row),matches=[];
function check(label,a,b,tol=0){near(a,b,tol,label);matches.push({label,published:a,local:b,absoluteDifference:Math.abs(a-b)});}
for(const k of ['modelAge','temperatureC','pressureMbar','CO2PartialMbar','CO2MoleFraction'])check(k,pub[k],cur[k],1e-12);
for(const k of ['greenhouseInputCO2Mbar','greenhouseDailyK','fallbackDailyK','geologicalHeatDailyK','relaxationCoolingDailyK','netDeltaTemperatureK'])check(k,pub.followingWholeStep[k],cur.followingWholeStep[k],1e-12);
for(let z=0;z<water.length;z++){
 const wp=row.hydrology.sites[z];for(const k of ['ice','liquid','vapor','groundTempC'])check('water/'+water[z].id+'/'+k,wp[k],frame.hydrology.sites[z][k],1e-10);
 for(const k of ['localPressureMbar','meltPointC','poreRetainedKgM2','exposedLiquidKgM2'])check('water/'+water[z].id+'/'+k,wp.diagnostics[k],frame.hydrology.sites[z].diagnostics[k],1e-10);
}
const publicProof={scope:'Immutable release published byte proof only, not a local browser rendering or a future frame',edition,generatedUtc:UTC,sourceCommit:r.sourceCommit,modelMs,UTCms:utc,
 projectedRowIndex:f[2],checkedFiles:checks,comparedNumericFields:matches.length,maxAbsDifference:Math.max(...matches.map(v=>v.absoluteDifference)),fields:matches};
const result={sourceCommit:'0e909b19bc73cefc08643bd7a13baac7bd5144ca',inputPins:{...pins,[codecPath]:sha(read(codecPath)),[opacityPath]:sha(read(opacityPath)),[opJS]:sha(read(opJS))},actualIX:cur,history,historicalAnchorRows:past,temperatureTermAttribution:attribution,waterSites:water,analyticTargetSensitivity:sensitivity,
  opacityDomain:{pressureGridMbar:pp,temperatureGridK:tt,nativeCompositionCO2moleFraction:.95,conditionalWidthMultiplier:widthMultiplier,localDiagnosticOnly:'Same homogeneous CO2 mole fraction used for the hydrostatic mass-coordinate illustration; not an actual vertical profile/OLR calculation',rows:optics},
  publicationProof:publicProof,independentLW:'NOT EVALUATED: no verified near-current matched numeric OLR/profile, no canonical flux inference, no alternate trajectory'};console.log(JSON.stringify(result,null,2));
