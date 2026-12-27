// climate-v4 joins a finite 1-m² H₂O column to the existing regional forcing.
// Nothing in these three columns represents a whole-planet mass or a population.
import {initialHydrology, stepHydrology, diagnoseHydrology} from './hydrology.js';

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
export function localWaterStep(old,geo,day,meanTemperatureBefore,meanTemperatureAfter,pAfter,meanMolarMass,liquidus){
  const opening=openingColumn(old,geo,day,meanTemperatureBefore),local=localT(meanTemperatureAfter,geo,day+1);
  const altitudeM=COLUMN_HEIGHT_M[geo.id],localPressureMbar=nearSurfacePressure(pAfter,meanTemperatureAfter,altitudeM,meanMolarMass);
  const x=stepHydrology(opening,{siteId:geo.id,localTempC:local,pressureMbar:localPressureMbar,liquidus});
  const water=x.coverage,liquidEndpoints=x.state.liquid>=LIQUID_REPORT_FLOOR?opening.liquidEndpoints+1:0;
  return {opening,column:{...x.state,liquidEndpoints},local,localPressureMbar,
    diagnostics:{...x.diagnostics,altitudeM,localPressureMbar,localTempC:local},flows:x.flows,
    water,waterGain:Math.max(0,water-old.water),waterLoss:Math.max(0,old.water-water),
    // Removed legacy spontaneous seed. No abiogenesis/biology model has been
    // validated yet. Surface wetness or abiotic H₂O phase changes cannot
    // release O₂, advance biological complexity or cause a settlement.
    life:0,complexity:0,settled:false,conducive:false,seed:0,livingGrowth:0,loss:0};
}
// A stock and intensive property must be sampled at the *same* instant.
// The step ledger is explicitly separate: never report the solution that may
// form at day's end as a solution measured while the selected frame is dry.
export function observeWater(x,geo,f,day,meanTemperatureC,referencePressureMbar,meanMolarMass,liquidus){
  const mix=(key)=>x.opening[key]+(x.column[key]-x.opening[key])*f;
  const stock={ice:mix('ice'),liquid:mix('liquid'),vapor:mix('vapor'),groundTempC:mix('groundTempC')};
  const altitudeM=COLUMN_HEIGHT_M[geo.id],localPressureMbar=nearSurfacePressure(referencePressureMbar,meanTemperatureC,altitudeM,meanMolarMass);
  const localTempC=localT(meanTemperatureC,geo,day+f);
  const instant=diagnoseHydrology(stock,{siteId:geo.id,localTempC,pressureMbar:localPressureMbar,liquidus});
  const {sensibleHeatMJ,latentHeatMJ,boundaryHeatMJ}=x.diagnostics;
  return {...stock,coverage:instant.coverage,flows:{...x.flows},energy:{sensibleHeatMJ,latentHeatMJ,boundaryHeatMJ},
    diagnostics:{...instant,altitudeM,localPressureMbar,localTempC},readiness:{
      waterPresent:stock.liquid>=LIQUID_REPORT_FLOOR,liquidEndpoints:x.opening.liquidEndpoints,
      chemistryAssessed:false,energyAssessed:false,replicatorObserved:false,seedEnabled:false,ready:null
    }};
}
