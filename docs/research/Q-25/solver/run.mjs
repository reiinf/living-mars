import {readFile,writeFile} from 'node:fs/promises';import {createHash} from 'node:crypto';import {pathToFileURL} from 'node:url';import {resolve} from 'node:path';import assert from 'node:assert/strict';
import {neglectedDrainageChallenge} from './external-challenge.mjs';import {runCycle,phaseLabel,FLOOR} from './cycle.mjs';
const DAY=86400000,HORIZON=36525,SUBDAILY_THROUGH=1450,C_G_MOL=12.0107;
export const sites=['valles','hellas','olympus'];
export async function dependencies(repo){
 const base=resolve(repo,'docs/research/Q-24/solver');
 const {solve,MW}=await import(pathToFileURL(resolve(base,'finite-carbon.mjs')));
 const {warmConstants}=await import(pathToFileURL(resolve(base,'empirical.mjs')));
 return {solve,MW,warmConstants};
}
export async function verifyBaseline(repo){
 const blobs=JSON.parse(await readFile(new URL('./baseline-blobs.json',import.meta.url),'utf8'));
 for(const [f,digest] of Object.entries(blobs)){
  const b=await readFile(resolve(repo,f));assert.equal(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex'),digest,f);
 }
}
export async function worldSampler(repo,deps,{noImpact=false}={}){
 const {createWorld}=await import(pathToFileURL(resolve(repo,'src/world.js')));
 const {HYDROLOGY_SITES}=await import(pathToFileURL(resolve(repo,'src/hydrology.js')));
 const spec=JSON.parse(await readFile(resolve(repo,'data/world.json'),'utf8'));
 if(spec.historyRevision!=='coupled-water-genesis-v1')throw Error('wrong IX revision');
 if(noImpact){spec.geology={gasMbarEq:0,heatDegreeEq:0};spec.chapters=spec.chapters.map(c=>({...c,heat:0,volatiles:0}));}
 const w=createWorld(spec);
 function sample(age){
  const s=w.sample(w.epoch+age*DAY);assert.equal(s.daily.engine,'climate-v9');
  const x=s.atmosphere.diagnostics.species.co2.moleFraction;
  return s.geochemistry.sites.map((g,i)=>{
    const h=s.hydrology.sites[i],prof=HYDROLOGY_SITES[g.siteId],dry=prof.dryGasMolM2;
    const packet={pressureAtm:g.localPressureMbar/1013.25,waterKg:g.liquidKgM2,
     waterVaporMol:h.vapor/deps.MW,gasCO2Mol:dry*x,nonCO2DryMol:dry*(1-x),
     dissolvedSaltKg:g.dissolvedSaltKgM2,drySaltKg:g.undissolvedSaltKgM2};
    const pco=packet.pressureAtm*packet.gasCO2Mol/(dry+packet.waterVaporMol);
    assert(Math.abs(pco*1013.25-g.gasPartialsMbar.co2)<1e-8);
    return {age,site:g.siteId,groundC:h.groundTempC,saltMolal:g.saltMolKgWater,iceKg:h.ice,vaporKg:h.vapor,
      packet,nextDayWaterFlows:h.flows,exposedKg:h.diagnostics.exposedLiquidKgM2};
  });
 }
 return {sample};
}
export function geometrySummary(rows,deps,{daily=true}={}){
 let episodes=[],crossings=[],was=null,maxWater=0,maxSalt=0,maxLiquid=0,grossSim=0,netLossDespiteMelt=0;
 const water0=rows[0].iceKg+rows[0].vaporKg+rows[0].packet.waterKg,salt0=rows[0].packet.dissolvedSaltKg+rows[0].packet.drySaltKg;
 let prev;
 for(const r of rows){
   const W=r.packet.waterKg,phase=phaseLabel(r,deps.warmConstants);
   if(was!==phase){episodes.push({phase,first:r.age,last:r.age,minW:W,maxW:W});was=phase;}
   const q=episodes.at(-1);q.last=r.age;q.minW=Math.min(q.minW,W);q.maxW=Math.max(q.maxW,W);maxLiquid=Math.max(maxLiquid,W);
   if(prev){
    const Wp=prev.packet.waterKg,di=r.iceKg-prev.iceKg,dv=r.vaporKg-prev.vaporKg,dw=W-Wp;
    const flows=prev.nextDayWaterFlows;
    if(daily&&r.age-prev.age===1&&flows?.melt>1e-12&&flows.freeze>1e-12){
      grossSim++;if(dw<0)netLossDespiteMelt++;
    }
    if((Wp===0)!==(W===0))crossings.push({from:prev.age,to:r.age,type:W===0?'liquid-disappears':'liquid-reappears',
      deltaIceKg:di,deltaVaporKg:dv,deltaLiquidKg:dw,...(daily&&r.age-prev.age===1?{nativeFullIntervalFlows:flows}:{})});
   }
   maxWater=Math.max(maxWater,Math.abs(r.iceKg+r.vaporKg+W-water0));maxSalt=Math.max(maxSalt,Math.abs(r.packet.dissolvedSaltKg+r.packet.drySaltKg-salt0));
   prev=r;
 }
 return {count:rows.length,water0Kg:water0,salt0Kg:salt0,maxLiquidKg:maxLiquid,maxNativeWaterResidualKg:maxWater,maxNativeSaltResidualKg:maxSalt,
  episodes,crossings,...(daily?{simultaneousPositiveMeltFreezeIntervals:grossSim,netLossDespitePositiveMeltIntervals:netLossDespiteMelt}:{})};
}
const base={loss:'closure',retention:0,reaccess:'warm',exposurePerDay:Infinity,selectiveVent:0};
export const scenarios={
 contactNone:{...base,exposurePerDay:0},
 closureRejection:{...base},
 closureRetained:{...base,retention:1},
 proRataRejection:{...base,loss:'pro-rata'},
 proRataRetainedRecover:{...base,loss:'pro-rata',retention:1},
 proRataRetainedNever:{...base,loss:'pro-rata',retention:1,reaccess:'none'},
 proRataHalfRetainedVent:{...base,loss:'pro-rata',retention:.5,selectiveVent:1},
 closureSlow:{...base,exposurePerDay:.01},
 proRataSlow:{...base,loss:'pro-rata',retention:1,exposurePerDay:.01},
 closureVented:{...base,selectiveVent:1}
};
const stateCompact=(s)=>({age:s.age,phase:s.phase,gasCO2Mol:s.gasCO2Mol,activeDICMol:s.activeDICMol,unresolvedWetMol:s.unresolvedWetMol,
  unresolvedNonliquidMol:s.unresolvedNonliquidMol,exportedCO2Mol:s.exportedCO2Mol,targetDICMol:s.targetDICMol,waterKg:s.waterKg});
export function summarize(rows,option,deps){
 // Verify horizon separately. Exact dry tail after last wet sample contributes no
 // chemistry; reduce persistently dry tail to a final row (no lost carbon event).
 const lastWet=rows.findLastIndex(r=>r.packet.waterKg>0);
 const lastIndex=Math.min(rows.length-1,Math.max(0,lastWet+1));
 const selected=rows.slice(0,lastIndex+1);
 if(lastIndex<rows.length-1)selected.push(rows.at(-1));
 const state=runCycle(selected,option,deps);
 let total={},maxErr=0,maxLocal=0,maxWet=0,maxUnknown=0,maxUnknownPerKg=0,maxUnknownAge=null,nWarm=0,nCold=0;
 const events=[];
 let prev=null,prevRow=null;
 for(let i=0;i<state.length;i++){
   const s=state[i],r=selected[i];for(const [k,v] of Object.entries(s.transfer))total[k]=(total[k]??0)+v;
   maxErr=Math.max(maxErr,Math.abs(s.carbonClosureMol));maxLocal=Math.max(maxLocal,s.activeDICMol+s.unresolvedWetMol+s.unresolvedNonliquidMol);
   maxWet=Math.max(maxWet,s.activeDICMol+s.unresolvedWetMol);maxUnknown=Math.max(maxUnknown,s.unresolvedNonliquidMol);
   if(s.unresolvedWetMol>0&&s.waterKg>0&&s.unresolvedWetMol/s.waterKg>maxUnknownPerKg){
    maxUnknownPerKg=s.unresolvedWetMol/s.waterKg;maxUnknownAge=s.age;
   }
   if(s.phase==='warm')nWarm++;else if(s.phase!=='dry')nCold++;
   if(!prev||prev.phase!==s.phase){events.push({type:'phase',...stateCompact(s)});}
   if(prev&&prev.phase!==s.phase){events.at(-1).prior={...stateCompact(prev),TgC:prevRow.groundC};}
   prev=s;prevRow=r;
 }
 const terminal=state.at(-1),first=state[0];
 return {initialGasMol:first.gasCO2Mol,initialOtherDryMol:first.otherDryMol,initialCMol:first.totalInitialCMol,
  options:{...option,exposurePerDay:option.exposurePerDay===Infinity?'instant-equilibrium':option.exposurePerDay},
  actualInputSamples:rows.length,evaluatedSamples:state.length,qualifiedWarmSamples:nWarm,unresolvedWetOrTraceSamples:nCold,
  terminal:stateCompact(terminal),terminalNonliquidGramsC:terminal.unresolvedNonliquidMol*C_G_MOL,terminalExportedGramsC:terminal.exportedCO2Mol*C_G_MOL,
  peakWaterAssociatedMol:maxWet,peakAnyNonGasLocalMol:maxLocal,peakSeparatedUnknownMol:maxUnknown,
  maxUnresolvedWetMolPerKgIfEntireStockStillWet:maxUnknownPerKg,maxUnresolvedRatioAge:maxUnknownAge,maxClosureMol:maxErr,
  gross:total,events};
}
async function scan(repo,deps,noImpact){
 const w=await worldSampler(repo,deps,{noImpact});
 const daily=Object.fromEntries(sites.map(s=>[s,[]])),fine=Object.fromEntries(sites.map(s=>[s,[]]));
 for(let i=0;i<=HORIZON;i++){
  const r=w.sample(i);for(const x of r){daily[x.site].push(x);if(!noImpact)fine[x.site].push(x);}
  if(!noImpact&&i<SUBDAILY_THROUGH){for(const f of [.25,.5,.75])for(const x of w.sample(i+f))fine[x.site].push(x);}
 }
 const geo={};for(const s of sites)geo[s]=geometrySummary(daily[s],deps);
 return {daily,fine,geo};
}
export async function research(repo){
 await verifyBaseline(repo);const deps=await dependencies(repo),actual=await scan(repo,deps,false),baseline=await scan(repo,deps,true);
 let res={baseline:'8adee82026c14ca24cb31494e637fd665f940f0d',worldRevision:'coupled-water-genesis-v1',nativeHorizon:36525,subdailyHorizon:SUBDAILY_THROUGH,
  semantics:'native age snapshots; 24h all interval, 6h through 1450 then 24h. Finite packet opened once at age 0. DIC/unknown/exports are mol C per hypothetical square metre; water/heat/salt/ambient pressure prescribed independently, no coupled feedback. Right-endpoint exposure.',
  externalStructuralChallenge:neglectedDrainageChallenge(),impact:{geometryDaily:actual.geo,geometrySixHourThenDaily:{},dailyScenarios:{},sixHourThenDailyScenarios:{}},noImpact:{geometryDaily:baseline.geo,scenarios:{}}};
 for(const s of sites){
  const ds=actual.daily[s],fs=actual.fine[s];res.impact.geometrySixHourThenDaily[s]=geometrySummary(fs,deps,{daily:false});
  res.impact.dailyScenarios[s]={};res.impact.sixHourThenDailyScenarios[s]={};
  for(const [k,o] of Object.entries(scenarios)){
   res.impact.dailyScenarios[s][k]=summarize(ds,o,deps);
   res.impact.sixHourThenDailyScenarios[s][k]=summarize(fs,o,deps);
  }
  res.noImpact.scenarios[s]={};for(const [name,o] of Object.entries(scenarios))res.noImpact.scenarios[s][name]=summarize(baseline.daily[s],o,deps);
 }
 return res;
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url){
 const [repo,out]=process.argv.slice(2);if(!(repo&&out))throw new Error('run.mjs <published IX+Q24 checkout> <out.json>');
 const res=await research(repo);await writeFile(out,JSON.stringify(res)+'\n');
 console.log('Q25 full scan: ',Object.fromEntries(sites.map(s=>[s,{daily:res.impact.geometryDaily[s].count,fine:res.impact.geometrySixHourThenDaily[s].count}])));
}
