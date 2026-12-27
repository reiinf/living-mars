import {canonical,replay} from './replay.mjs';
import {advance,begin,elements} from './mineral-contact.mjs';
const world=await canonical(process.argv[2]);
const cases={
  reference:{},
  'low activation stress':{params:{activationKJMol:30}},
  'zero thermal suppression stress':{params:{activationKJMol:0}},
  'weaker salinity suppression':{params:{brineFactorAt23Wt:1}},
  'pH2 fast acid bounded':{params:{pH:2}},
  'pH7 slow neutral':{params:{pH:7}},
  'limited reactive surface':{params:{maxExposedAreaM2:.01}},
  'limited acid':{opening:{acidMol:.00001}},
  'zero acid':{opening:{acidMol:0}},
  'no mineral':{opening:{fayaliteMol:0}},
  'include metastable-liquid stress':{params:{stableOnly:false}},
  'liquidus interpolation +/-0.02C':{params:{liquidusToleranceC:.02}},
  'disabled':{params:{enabled:false}}
};
const early={};
for(const toDay of [43,45,46,60,120,365,1460,3652]){
  early[toDay]=replay(world,{toDay,caseOptions:cases});
}
const precision={};for(const stepDays of [1,.25,.125,1/24]){
  precision[stepDays]=replay(world,{toDay:60,stepDays,siteId:'hellas'});
}
const noLiquid=replay(world,{toDay:365,dry:true,caseOptions:{reference:{}}});
const fixed=(temperatureC,saltFraction,waterKg,days)=>{let r=begin();let extent=0;for(let i=0;i<days;i++){
  const step=advance(r,{liquidKg:waterKg,stable:true,tempK:temperatureC+273.15,waterActivity:saltFraction>=.20?.8:.99,saltMassFraction:saltFraction},86400);
  r=step.state;extent+=step.extentMol;
}return {extentMol:extent,FeReleasedMg:r.releasedFeII*55845,stocks:r,atomResidual:Math.max(...Object.keys(elements(r)).map(k=>Math.abs(elements(r)[k]-elements(begin())[k])))};};
const controls={
  'cold short':fixed(-19,.233,.8,1),
  'cold long':fixed(-19,.233,.8,100),
  'warm short':fixed(10,.01,1,1),
  'warm long':fixed(10,.01,1,100),
  'warm 1000 days':fixed(10,.01,1,1000),
  'warm dry prevented':noLiquid
};
console.log(JSON.stringify({version:world.version,cases,canonical:early,precision,controls},null,2));
