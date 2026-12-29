// Independent exported-summary checks. This uses the open IX API for the no-impact
// comparator; it does not import Q25's worldSampler, geometrySummary or summarize.
import fs from 'node:fs'; import {resolve,join} from 'node:path'; import {pathToFileURL} from 'node:url';import assert from 'node:assert/strict';import {createHash} from 'node:crypto';
const repo=resolve(process.argv[2]||'mars-q24-release'),result=resolve(process.argv[3]||'q25-solver/docs/research/Q-25/solver/results.json'); const r=JSON.parse(fs.readFileSync(result)),scan=JSON.parse(fs.readFileSync(new URL('./native-scan.json',import.meta.url))); let N=0,err=0;
const fields=['activeDICMol','unresolvedWetMol','unresolvedNonliquidMol','exportedCO2Mol','gasCO2Mol'];
function close(a,b,t=2e-11){err=Math.max(err,Math.abs(a-b));assert(Math.abs(a-b)<=t*Math.max(1,Math.abs(a),Math.abs(b)),JSON.stringify([a,b]));N++;}
function mergedWet(episodes){const ans=[];for(const e of episodes){if(e.phase==='dry')continue;if(ans.length&&ans.at(-1).end+1===e.first)ans.at(-1).end=e.last;else ans.push({start:e.first,end:e.last});}return ans;}
for(let id of ['valles','hellas','olympus']){
 const g=r.impact.geometryDaily[id];assert.equal(g.count,36526);assert.deepEqual(mergedWet(g.episodes),scan.daily[id].wetIntervals);assert.deepEqual(g.episodes.filter(x=>x.phase==='warm').map(x=>({start:x.first,end:x.last})),scan.daily[id].warmIntervals);assert.equal(g.simultaneousPositiveMeltFreezeIntervals,scan.daily[id].rowsWithFreezeAndMelt);
 const exits=g.crossings.filter(x=>x.type==='liquid-disappears');for(const e of exits){assert(e.deltaIceKg>0&&e.deltaVaporKg<0&&e.deltaLiquidKg<0);close(e.deltaIceKg+e.deltaVaporKg+e.deltaLiquidKg,0);}
 close(g.maxLiquidKg,scan.daily[id].maxLiquid.waterKg); const f=r.impact.geometrySixHourThenDaily[id];assert.equal(f.count,36526+1450*3);assert.deepEqual(f.episodes.filter(x=>x.phase==='warm').map(x=>({start:x.first,end:x.last})),scan.quarter[id].warmIntervals);
 // No real reservoir named carbonate or CO2 ice; numeric sums and transfers are finite ledger only.
 for(const source of [r.impact.dailyScenarios[id],r.impact.sixHourThenDailyScenarios[id],r.noImpact.scenarios[id]])for(const [name,v] of Object.entries(source)){
    const ar=[v.terminal,...v.events.filter(e=>e.prior).map(e=>e.prior),...v.events];for(const s of ar){for(const k of fields)assert(Number.isFinite(s[k])&&s[k]>=0);close(fields.reduce((a,k)=>a+s[k],0),v.initialCMol); if(s.phase==='dry')assert.equal(s.activeDICMol+s.unresolvedWetMol,0);if(s.phase!=='warm')assert.equal(s.targetDICMol,null);}
    const gross=v.gross,Cend=v.terminal; // initial all gaseous, no new stocks.
    close(gross.warmUptakeMol+gross.reaccessMol-gross.warmOutgasMol-gross.coldRejectMol-gross.coldIsolateMol,Cend.activeDICMol+Cend.unresolvedWetMol);
    close(gross.coldIsolateMol-gross.reaccessMol,Cend.unresolvedNonliquidMol);close(gross.exportMol,Cend.exportedCO2Mol);close(Cend.unresolvedNonliquidMol*12.0107,v.terminalNonliquidGramsC);close(Cend.exportedCO2Mol*12.0107,v.terminalExportedGramsC);close(v.initialCMol+gross.warmOutgasMol+gross.coldRejectMol-gross.warmUptakeMol-gross.exportMol,Cend.gasCO2Mol);
    if(name==='contactNone'||id==='olympus'||source===r.noImpact.scenarios[id]){assert.equal(v.peakWaterAssociatedMol+v.peakSeparatedUnknownMol+v.terminalExportedGramsC,0);}
 }
}
const {createWorld,DAY}=await import(pathToFileURL(join(repo,'src/world.js'))),spec=JSON.parse(fs.readFileSync(join(repo,'data/world.json')));
// Same explicit research counterfactual: turn off existing finite heat/gas stocks and source terms.
spec.geology={gasMbarEq:0,heatDegreeEq:0};spec.chapters=spec.chapters.map(x=>({...x,heat:0,volatiles:0}));const w=createWorld(spec),counts={};for(let age=0;age<=36525;age++){let s=w.sample(w.epoch+age*DAY);for(let i=0;i<3;i++){let h=s.hydrology.sites[i],g=s.geochemistry.sites[i];let a=counts[g.siteId]??={rows:0,nwet:0,minGroundC:Infinity,maxGroundC:-Infinity};a.rows++;if(h.liquid>0)a.nwet++;a.minGroundC=Math.min(a.minGroundC,h.groundTempC);a.maxGroundC=Math.max(a.maxGroundC,h.groundTempC);}}
for(const [id,v] of Object.entries(counts)){assert.equal(v.nwet,0);assert.equal(r.noImpact.geometryDaily[id].episodes.length,1);assert.equal(r.noImpact.geometryDaily[id].episodes[0].phase,'dry');assert.equal(v.rows,36526);}
// Check API cannot bypass zero-strong-ion ledger.
const kernel=resolve(dirnameOf(result),'cycle.mjs');const {runCycle}=await import(pathToFileURL(kernel));const {solve}=await import(pathToFileURL(join(repo,'docs/research/Q-24/solver/finite-carbon.mjs'))),{warmConstants}=await import(pathToFileURL(join(repo,'docs/research/Q-24/solver/empirical.mjs')));
function dirnameOf(x){return x.slice(0,x.lastIndexOf('/'));}
const p={waterKg:1,pressureAtm:.1,gasCO2Mol:.1,nonCO2DryMol:.01,waterVaporMol:0,dissolvedSaltKg:0,drySaltKg:0};const r1={age:0,groundC:0,saltMolal:0,packet:p};let rejects=0;for(const k of ['NaOHmol','HClmol','liquidCarbonMol'])for(const age of [0,1]){let rows=age===0?[{...r1,packet:{...p,[k]:.01}}]:[r1,{...r1,age,packet:{...p,[k]:.01}}];assert.throws(()=>runCycle(rows,{}, {solve,warmConstants}));rejects++;}
const ext=r.externalStructuralChallenge;assert.deepEqual(ext.reference,{iceFraction:.323,underlyingLiquidFraction:.669,gasFraction:.008});close(ext.gasOverestimateFactorIfIceCorrect,(1-.323)/.008);close(ext.iceOverestimateFactorIfGasCorrect,(1-.008)/.323);close(ext.missingCompartmentAbsoluteFraction,.669);
console.log(JSON.stringify({externalStructuralArithmeticVerified:true,resultSHA256:createHash('sha256').update(fs.readFileSync(result)).digest('hex'),kernelSHA256:createHash('sha256').update(fs.readFileSync(kernel)).digest('hex'),verifiedLedgerSummaryEquations:N,maxAbsMolOrGramComparisonError:err,noImpactNativeDaily:counts,chargeInjectionRejections:rejects},null,2));
