// climate-v4 joins a finite 1-m² H₂O column to the existing regional forcing.
// Nothing in these three columns represents a whole-planet mass or a population.
import {initialHydrology, stepHydrology, stepHydrologyTimed, diagnoseHydrology} from './hydrology.js';
import {stepHydrologyCoupled} from './hydrology-coupled.js';
const DAY_SECONDS=86400;
/** Explicit divisor of one Earth day; no rounding of elapsed time. The
 * experimental path intentionally uses a resolved, fixed daily boundary. */
export function validateHydrologyStepSeconds(seconds){
  if(!(Number.isInteger(seconds)&&seconds>0&&seconds<=DAY_SECONDS&&DAY_SECONDS % seconds===0&&seconds>=900))
    throw Error('Экспериментальный шаг должен делить 86400 секунд и быть не короче 900 секунд');
  return seconds;
}

// Bilinear values at the three fixed coordinates, from the bundled 0.5°
// MOLA grid, rounded to the centimetre for exact replay. See integration tests.
export const COLUMN_HEIGHT_M=Object.freeze({valles:-4181.25,hellas:-6237.50,olympus:19443.75});
export const LIQUID_REPORT_FLOOR=1e-6; // kg/m²; a display/event threshold, not a biological one
const G_MARS=3.71, R_CO2=188.9, UNIVERSAL_R=8314.462618; // J/(kmol K)
export function nearSurfacePressure(pMbar,meanTemperatureC,altitudeM,meanMolarMass){
  const tk=meanTemperatureC+273.15;
  if(!(tk>0)||!Number.isFinite(tk)||!Number.isFinite(pMbar)||pMbar<0||!Number.isFinite(altitudeM))
    throw Error('Некорректные параметры барометрической колонки');
  // V4 uses its pinned CO₂ approximation; V5 uses the resolved mixture.
  // Isothermal, ideally mixed column referenced to the areoid.
  // P in mbar throughout, z in m, R in J kg^-1 K^-1, T in kelvins.
  const R=meanMolarMass===undefined?R_CO2:UNIVERSAL_R/meanMolarMass;
  if(!(R>0&&Number.isFinite(R)))throw Error("Некорректная молярная масса атмосферы");
  return pMbar*Math.exp(-G_MARS*altitudeM/(R*tk));
}
const localT=(t,geo,day)=>t+geo.warmth+3*Math.sin(day*.14+geo.lat*.024);
export function openingColumn(old,geo,day,meanTemperatureC){
  if(old.column)return old.column;
  // Canonical boundary: dry and lifeless. A non-dry historical scenario
  // needs an explicit mass migration; never infer kg/m² from an area fraction.
  if(old.water!==0||old.life!==0||old.complexity!==0||old.settled)
    throw Error('Нужен отдельный переход масс: предыдущая область уже не сухая и безжизненная');
  return {...initialHydrology(geo.id,undefined,localT(meanTemperatureC,geo,day)),liquidEndpoints:0};
}
export function localWaterStep(old,geo,day,meanTemperatureBefore,meanTemperatureAfter,pAfter,meanMolarMass,liquidus,experimentalSeconds,coupled=false){
  const opening=openingColumn(old,geo,day,meanTemperatureBefore),local=localT(meanTemperatureAfter,geo,day+1);
  const altitudeM=COLUMN_HEIGHT_M[geo.id],localPressureMbar=nearSurfacePressure(pAfter,meanTemperatureAfter,altitudeM,meanMolarMass);
  const conditions={siteId:geo.id,localTempC:local,pressureMbar:localPressureMbar,liquidus};
  // Keep the canonical IV/V/VI/VII/VIII branch and shape unchanged.
  const seconds=experimentalSeconds===undefined?DAY_SECONDS:validateHydrologyStepSeconds(experimentalSeconds);
  let x,substeps;
  if(coupled){if(experimentalSeconds!==undefined)throw Error('IX is a single canonical step');x=stepHydrologyCoupled(opening,conditions,DAY_SECONDS);}
  else if(seconds===DAY_SECONDS)x=stepHydrology(opening,conditions);
  else {
    let a=opening, boundaryHeatMJ=0, latentHeatMJ=0,sensibleHeatMJ=0;
    substeps=[opening];
    let flows;
    for(let i=0;i<DAY_SECONDS/seconds;i++){
      const b=stepHydrologyTimed(a,conditions,seconds);
      if(i===0)flows=Object.fromEntries(Object.keys(b.flows).map(k=>[k,0]));
      for(const k of Object.keys(b.flows))flows[k]+=b.flows[k];
      boundaryHeatMJ+=b.diagnostics.boundaryHeatMJ;
      sensibleHeatMJ+=b.diagnostics.sensibleHeatMJ;
      latentHeatMJ+=b.diagnostics.latentHeatMJ;
      a=b.state;x=b;
      substeps.push(a);
    }
    x={...x,flows,diagnostics:{...x.diagnostics,boundaryHeatMJ,sensibleHeatMJ,latentHeatMJ}};
  }
  const water=x.coverage,liquidEndpoints=x.state.liquid>=LIQUID_REPORT_FLOOR?opening.liquidEndpoints+1:0;
  return {opening,column:{...x.state,liquidEndpoints},local,localPressureMbar,
    diagnostics:{...x.diagnostics,altitudeM,localPressureMbar,localTempC:local},flows:x.flows,
    ...(substeps?{substeps,experimentalSeconds:seconds}:{}),...(coupled?{coupledConditions:conditions}:{}),water,waterGain:Math.max(0,water-old.water),waterLoss:Math.max(0,old.water-water),
    // Removed legacy spontaneous seed. No abiogenesis/biology model has been
    // validated yet. Surface wetness or abiotic H₂O phase changes cannot
    // release O₂, advance biological complexity or cause a settlement.
    life:0,complexity:0,settled:false,conducive:false,seed:0,livingGrowth:0,loss:0};
}
// A stock and intensive property must be sampled at the *same* instant.
// The step ledger is explicitly separate: never report the solution that may
// form at day's end as a solution measured while the selected frame is dry.
export function observeWater(x,geo,f,day,meanTemperatureC,referencePressureMbar,meanMolarMass,liquidus){
  // For a timed candidate, the sampled phase stocks come from bracketing
  // substep endpoints, never from an advance with the *next* day's conditions.
  // This piecewise linear interpolation is not independent subdaily physics.
  let a=x.opening,b=x.column,g=f;
  if(x.substeps){
    const n=x.substeps.length-1,z=Math.min(n,Math.max(0,f*n)),i=Math.min(n-1,Math.floor(z));
    a=x.substeps[i];b=x.substeps[i+1];g=z-i;
  }
  const mix=(key)=>a[key]+(b[key]-a[key])*g;
  const stock=x.coupledConditions?(f===0?{ice:a.ice,liquid:a.liquid,vapor:a.vapor,groundTempC:a.groundTempC}:f===1?{ice:b.ice,liquid:b.liquid,vapor:b.vapor,groundTempC:b.groundTempC}:stepHydrologyCoupled(x.opening,x.coupledConditions,f*DAY_SECONDS).state):{ice:mix('ice'),liquid:mix('liquid'),vapor:mix('vapor'),groundTempC:mix('groundTempC')};
  const altitudeM=COLUMN_HEIGHT_M[geo.id],localPressureMbar=nearSurfacePressure(referencePressureMbar,meanTemperatureC,altitudeM,meanMolarMass);
  const localTempC=localT(meanTemperatureC,geo,day+f);
  const instant=diagnoseHydrology(stock,{siteId:geo.id,localTempC,pressureMbar:localPressureMbar,liquidus});
  const {sensibleHeatMJ,latentHeatMJ,boundaryHeatMJ}=x.diagnostics;
  return {...stock,coverage:instant.coverage,flows:{...x.flows},energy:{sensibleHeatMJ,latentHeatMJ,boundaryHeatMJ},
    ...(x.coupledConditions?{numericalBoundary:{scope:'held-daily-endpoint',method:'q23-coupled-v1',elapsedSeconds:f*DAY_SECONDS,temperatureC:x.local,pressureMbar:x.localPressureMbar}}:{}),
    ...(x.substeps?{experimentalBoundary:{scope:'held-daily-endpoint',stepSeconds:x.experimentalSeconds,temperatureC:x.local,pressureMbar:x.localPressureMbar}}:{}),
    diagnostics:{...instant,altitudeM,localPressureMbar,localTempC},readiness:{
      waterPresent:stock.liquid>=LIQUID_REPORT_FLOOR,liquidEndpoints:x.opening.liquidEndpoints,
      chemistryAssessed:false,energyAssessed:false,replicatorObserved:false,seedEnabled:false,ready:null
    }};
}
