// Dimensional checks independent of the climate engine. No upstream values are observations.
export const G=3.71,RADIUS=3389500,AREA=4*Math.PI*RADIUS**2,KG_MBAR=100*AREA/G,DT=86400;
export const M={co2:44.0095,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40,h2o:18.01528};
const pos=(x,allow0=false)=>{if(!Number.isFinite(x)||(allow0?x<0:x<=0))throw Error('positive finite input required');return x};
export function composition(weight){const entries=Object.entries(weight);
  let p=0,moles=0;for(const [k,q] of entries){if(!(k in M))throw Error('species');pos(q,true);p+=q;moles+=q/M[k];}
  return {weight:p,massKg:p*KG_MBAR,meanMolarMass:moles?p/moles:null,
    partials:Object.fromEntries(entries.map(([k,q])=>[k,moles?p*q/M[k]/moles:0]))};
}
// NIST WebBook, data Giauque & Egan 1937, fit permitted only 154.26..195.89 K.
export function co2FrostFromMbar(p){pos(p);const t=1301.679/(6.81228-Math.log10(p/1000))+3.494;
  if(t<154.26||t>195.89)throw Error('outside Antoine fit');return t;}
const gasR=m=>8314.46261815324/pos(m);
export function criticalSpeedFactor(gamma){if(!(gamma>1&&gamma<=5/3))throw Error('gamma outside ideal gas range');
  return Math.sqrt(gamma)*(2/(1+gamma))**((1+gamma)/(2*(gamma-1)));}
export function sourceScreen(qMbarDay,deep,d=12,p0=198){pos(qMbarDay);pos(d);pos(p0);
  const a=Math.PI*(d*500)**2, mdot=qMbarDay*KG_MBAR/DT;
  const mix=composition(deep),xCO2=mix.partials.co2/mix.weight, T=co2FrostFromMbar(p0*xCO2);
  // Optimistic over the modeled mix: heaviest constituent maximises density;
  // gamma<=5/3 (monatomic upper bound); no friction; every m² passes gas.
  const c=criticalSpeedFactor(5/3),Rs=gasR(Math.max(...Object.keys(deep).filter(k=>deep[k]>0).map(k=>M[k])));
  const maxFlux=p0*100*c/Math.sqrt(Rs*T),minArea=mdot/maxFlux;
  return {firstDayQ:qMbarDay,mdotKgS:mdot,craterFootprintKm2:a/1e6,
    requiredFluxKgM2S:mdot/a,sourceCO2MoleFraction:xCO2,sourceCO2FrostK:T,
    largestAllowedTemperatureForFootprintK:(a*c*p0*100/mdot)**2/Rs,
    optimisticCriticalFluxKgM2S:maxFlux,optimisticMinimumAreaKm2:minArea/1e6,
    minimumAreaInFootprints:minArea/a,initialStoredMassKg:mix.massKg,
    notActualVentGeometry:true};
}
export function drivingMbar(remaining,initial,exponent,p0=198){pos(remaining,true);pos(initial);pos(exponent,true);pos(p0);
  if(remaining>initial+1e-8)throw Error('deep store exceeds initial');
  return p0*Math.min(1,remaining/initial)**exponent;
}
// Isolate the pressure drive without rewriting any baseline physical operator.
export function gateFactor(pAir,drive,p0=198){pos(pAir,true);pos(drive,true);pos(p0);
  if(drive>p0+1e-8)throw Error('new source');return pAir>=p0?0:Math.min(1,Math.max(0,drive-pAir)/(p0-pAir));
}
// Independent closed-form root for a global DRY single source, no sinks, equilibrium only:
export function endpoint(initialAir,initialDeep,exponent,p0=198){pos(initialAir,true);pos(initialDeep);
  let low=0,high=initialDeep;for(let i=0;i<80;i++){const m=(low+high)/2;
    if(initialAir+m<drivingMbar(initialDeep-m,initialDeep,exponent,p0))low=m;else high=m;}
  return initialAir+(low+high)/2;
}
export function areaReceipt(localKg,areaM2=1){pos(localKg,true);pos(areaM2,true);return {
  areaM2,localKg,ifAllAtmosphericGlobalMbar:localKg/KG_MBAR,
  // kg means mass in area, not density; compare the WHOLE planet to one sample.
  ifNaivelyExtrapolatedGlobalMbar:areaM2?G*localKg/areaM2/100:null
};}

// Conditional two-carrier latent ledger, not a phase-forecast or claim about order.
// Positive proposed mass sublimates into atmosphere. Same previously available heat
// must not be used by both CO2 and H2O; unmet demand remains SOLID.
export function phaseLedger({initialKg,requestedKg,availableJ,order}){
 const L={co2:590000,h2o:2834000};pos(availableJ,true);
 if(!order||order.length!==2||new Set(order).size!==2||order.some(k=>!Object.hasOwn(L,k)))throw Error('distinct paths required');
 const moved={},remaining={};let heat=availableJ;
 for(const k of order){const initial=pos(initialKg[k],true),request=pos(requestedKg[k],true);
   moved[k]=Math.min(initial,request,heat/L[k]);remaining[k]=initial-moved[k];heat=Math.max(0,heat-moved[k]*L[k]);}
 return {movedKg:moved,remainingKg:remaining,unusedJ:heat,
   usedJ:moved.co2*L.co2+moved.h2o*L.h2o,
   airWeightGainMbar:(moved.co2+moved.h2o)/KG_MBAR};
}

