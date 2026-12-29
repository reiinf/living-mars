import {narrowCO2Target} from './co2-response.js';
// V5 atmosphere owns resolved dry gas masses, not the pre-existing empirical heat impulse.
import {mean,oxygenAt} from './climate.js';
import {ATMOSPHERE_PARAMETERS,openAtmosphere,stepAtmosphere} from './atmosphere.js';
import {v6Escape} from './species-escape.js';

export const CO2_REFERENCE_PARTIAL_MBAR=6.36*.955;
const fraction=(left,initial)=>initial>0?Math.sqrt(Math.max(0,Math.min(1,left/initial))):0;
export function resolvedAirStep(s,c,weather,initial){
 const selective=['climate-v6','climate-v7','climate-v8','climate-v9'].includes(c.engine);
 if(selective&&!s.gasState)throw Error('Для смены расчёта утечки необходим существующий баланс газов');
 const gasOpening=s.gasState??openAtmosphere(s.pressure,oxygenAt(s),s.geology.gas);
 // VIII: the area of three monitored square metres cannot set a whole-planet sink.
 // Keep the inherited dry default (a reference assumption, NOT measured kinetics).
 const oxidationFraction=['climate-v8','climate-v9'].includes(c.engine)?ATMOSPHERE_PARAMETERS.defaultOxidationFraction:
  .006+.009*(1-mean(s.sites.map(x=>x.water)));
 const gas=stepAtmosphere(gasOpening,{tempC:s.temp,weather,volatiles:c.volatiles,
  initialGasMbarEq:initial.gasMbarEq,oxygenOxidationFraction:oxidationFraction,...(selective?{escapeOperator:v6Escape,compensateEscape:true,escapeCarry:s.escapeCarry}:{})});
 const {pressureMbar:pressure,oxygenMbar,meanMolarMass,species}=gas.diagnostics;
 const {mixing,binding,escape:oxygenEscaping}=gas.oxygenPartialChanges;
 // The old thermal budget and relaxation law stay finite and on the same
 // scale. Only the greenhouse proxy now responds to CO2 rather than P_total.
 // Not radiative transfer; no invented IR response of unmodelled species.
 const heatActivity=fraction(s.geology.heat,initial.heatDegreeEq),k=.012*weather;
 const heatSupply=Math.min(s.geology.heat,65.5*k*c.heat*heatActivity);
 const greenhouseCO2Mbar=species.co2.partialMbar;
 const greenhouse=['climate-v8','climate-v9'].includes(c.engine)?narrowCO2Target(greenhouseCO2Mbar)*k:.017*(greenhouseCO2Mbar-CO2_REFERENCE_PARTIAL_MBAR)*k;
 const cooling=(-63-s.temp)*k;
 return {pressure,temp:s.temp+heatSupply+greenhouse+cooling,oxygenMbar,meanMolarMass,
  volatiles:gas.degassedMbarEq,phototrophy:0,oxidation:gas.boundMbarEq,
  escape:gas.escapedMbarEq,oxygenEscape:-oxygenEscaping,oxygenBindingPartial:-binding,
  oxygenMixingDelta:mixing,heatSupply,greenhouse,cooling,greenhouseCO2Mbar,
  greenhouseReferenceCO2Mbar:CO2_REFERENCE_PARTIAL_MBAR,oxygenMode:'resolved',wetLife:0,
  heatActivity,gasActivity:gas.gasActivity,gasOpening,gasState:gas.state,gasFlows:gas.flows,
  gasDiagnostics:gas.diagnostics,...(selective?{escapeDiagnosis:gas.escapeDiagnosis,escapeCarry:gas.escapeCarry}:{})};
}
