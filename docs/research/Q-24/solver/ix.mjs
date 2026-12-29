import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path'; import {readFile} from 'node:fs/promises';
import {MW} from './finite-carbon.mjs';
// This uses only published public sampling API, never a proxy temperature map or a future frame.
export async function ixModel(repo){
 repo=resolve(repo); const mod=await import(pathToFileURL(resolve(repo,'src/world.js')));
 const {HYDROLOGY_SITES}=await import(pathToFileURL(resolve(repo,'src/hydrology.js')));
 const spec=JSON.parse(await readFile(resolve(repo,'data/world.json'),'utf8'));
 if(spec.historyRevision!=='coupled-water-genesis-v1')throw Error('wrong history, expecting IX');
 const w=mod.createWorld(spec);
 function sample(age){
  const s=w.sample(w.epoch+age*86400000);
  if(s.daily.engine!=='climate-v9')throw Error('wrong engine');
  const x=s.atmosphere.diagnostics.species.co2.moleFraction;
  return s.geochemistry.sites.map((g,i)=>{
    const h=s.hydrology.sites[i],prof=HYDROLOGY_SITES[g.siteId],dry=prof.dryGasMolM2;
    const packet={pressureAtm:g.localPressureMbar/1013.25, waterKg:g.liquidKgM2,
     vaporWaterKg:h.vapor,waterVaporMol:h.vapor/MW,gasCO2Mol:dry*x,nonCO2DryMol:dry*(1-x),
     dissolvedSaltKg:g.dissolvedSaltKgM2,drySaltKg:g.undissolvedSaltKgM2};
    const pco=packet.pressureAtm*packet.gasCO2Mol/(dry+packet.waterVaporMol);
    if(Math.abs(pco*1013.25-g.gasPartialsMbar.co2)>1e-8)throw Error('incompatible dry-gas/vapour pressure units');
    return {age,site:g.siteId,groundC:h.groundTempC,saltMolal:g.saltMolKgWater,saltGkgSolution:g.saltMassFraction===null?null:1000*g.saltMassFraction,
      areaFraction:h.coverage,exposedWaterKg:h.diagnostics.exposedLiquidKgM2,dryMoles:dry,dryCO2Fraction:x,
      poreWaterKg:h.diagnostics.poreRetainedKgM2,columnHeatCapacityMJperK:prof.heatCapacityMJ,
      initialPco2Atm:pco,packet};
  });
 }
 const policy=JSON.parse(await readFile(resolve(repo,'data/observation-clock.json'),'utf8'));
 const {createObservationClock}=await import(pathToFileURL(resolve(repo,'src/observation-clock.js')));
 const clock=createObservationClock(w.epoch,policy);
 return {sample,epoch:w.epoch,observedUTC:age=>clock.asOfUtc(w.epoch+age*86400000)};
}
