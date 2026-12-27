/** Independent adapters to the three conditional research kernels. Those kernels
 * are tested by their authors too. Here we never trust their returned closure
 * fields, never create new sources, and independently tally reported transfers.
 */
import fs from 'node:fs';
import {resolve,dirname} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import assert from 'node:assert/strict';
import {auditWaterKg,auditEnergyJ,auditMoles,near} from './audit.mjs';
const home=dirname(fileURLToPath(import.meta.url));
const root=resolve(process.argv[2]??(fs.existsSync(resolve(home,'../Q-07/living-mars/src/world.js'))?resolve(home,'../Q-07/living-mars'):null)??(fs.existsSync(resolve(home,'../living-mars/src/world.js'))?resolve(home,'../living-mars'):resolve(home,'../../..')));
process.env.LIVING_MARS_ROOT=root;
const sibling=(group,name)=>{
 const paths=[resolve(home,group,name),resolve(home,'../mars-next-'+group,name)];const path=paths.find(f=>fs.existsSync(f));if(!path)throw Error('Missing '+name);return import(pathToFileURL(path).href);
};
const D=await sibling('diurnal','diurnal.mjs'),S=await sibling('subsurface','subsurface.mjs'),C=await sibling('chemistry','mineral-contact.mjs');
const {createWorld,DAY,SITES}=await import(pathToFileURL(resolve(root,'src/world.js')).href),{HYDROLOGY_SITES}=await import(pathToFileURL(resolve(root,'src/hydrology.js')).href);
const w=createWorld(JSON.parse(fs.readFileSync(resolve(root,'data/world.json')))),snapshot=age=>w.sample(w.epoch+age*DAY);
const maxima={waterKg:0,energyJ:0,chemMol:0};let rows=0;
const observe=(wat,en)=>{maxima.waterKg=Math.max(maxima.waterKg,wat.maxErrorKg,wat.totalErrorKg);maxima.energyJ=Math.max(maxima.energyJ,en.maxStoreErrorJ,en.totalErrorJ);rows++;};
const phaseEdges=f=>[['ice','liquid','melt'],['liquid','ice','freeze'],['ice','vapor','sublimation'],['vapor','ice','deposition'],['liquid','vapor','evaporation'],['vapor','liquid','condensation']].map(([from,to,k])=>({from,to,kg:f[k]}));
const phase=s=>({ice:s.wet.ice,liquid:s.wet.liquid,vapor:s.wet.vapor});
function heatD(p,s){
 const Ts=p.layout==='buried'?s.dryT:s.wet.groundTempC,Td=p.layout==='buried'?s.wet.groundTempC:p.layout==='shallow'?s.dryT:Ts;
 const latent=334000*s.wet.liquid+2834000*s.wet.vapor;
 return {skin:p.Cs*Ts+(p.layout!=='buried'?latent:0),deep:p.Cd*Td+(p.layout==='buried'?latent:0)};
}
const {frames}=D.canonical(1589);
for(const [i,geo] of SITES.entries())for(const layout of ['whole','buried','shallow']){
 const p=D.parameters(geo.id,{layout}),n=layout==='whole'?1:96;
 for(const d of [0,43,44,65,1585,1586]){
  const frame=frames[d].sites[i],next=frames[d+1].sites[i],opening=D.init(p,frame),z=D.integrateDay(p,opening,geo,d,frame,next,n);
  const dt=86400/n;let state=opening;
  for(let k=0;k<n;k++){
   const f=(k+1)/n,force={qbase:z.qbaseJ/86400,sw:D.insolation(d*86400+(k+.5)*dt,geo.lat,geo.lon).toa*p.solarScale*(1-p.albedo)*p.transmission,
    swRef:z.rawSWMeanW,radRef:z.ref,pressure:frame.p+(next.p-frame.p)*f,pco2:frame.pco2+(next.pco2-frame.pco2)*f};
   const v=D.advance(p,state,force,dt),l=v.ledger;
   const wat=auditWaterKg(phase(state),phase(v.state),phaseEdges(v.flows));
   near(l.solarAbsorbedJ,force.sw*dt,{absolute:1e-8},'explicit incident scenario');near(l.solarMeanDebitedJ,force.swRef*dt,{absolute:1e-8},'mathematical debit');
   const en=auditEnergyJ(heatD(p,state),heatD(p,v.state),{
    internal:[{from:'skin',to:'deep',J:l.skinToDeepJ},{from:'deep',to:'skin',J:l.deepToSkinJ}],
    boundary:[
     {channel:'prescribed V6 boundary',store:p.Cd?'deep':'skin',inJ:l.baseInJ,outJ:l.baseOutJ},
     // IMPORTANT: recentering is a mathematical constraint, not measured radiative power.
     {channel:'conditional recentered anomaly',store:'skin',inJ:l.solarAbsorbedJ+l.dampingReferenceJ,outJ:l.solarMeanDebitedJ+l.thermalRadiationTermJ+l.sensibleTermJ}
    ]},{allowedBoundary:['prescribed V6 boundary','conditional recentered anomaly']});
   observe(wat,en);state=v.state;
  }
  assert.deepEqual(state,z.state,'independent substep replay equals reported day');
  if(layout==='whole')for(const key of ['ice','liquid','vapor','groundTempC'])near(state.wet[key],next[key],{absolute:1e-9,relative:1e-10},'disabled one-day control');
 }
}
const massS=s=>({surface:s.iceSurfaceKg,buried:s.iceBuriedKg,vapor:s.vaporKg,exported:s.trapKg});
const heatS=(s,m)=>({surface:1e6*m.cs*s.surfaceC,buried:1e6*m.cb*s.buriedC,vapor:2834000*s.vaporKg,exported:2834000*s.trapKg});
const exportKg=[];
for(const [i,geo] of SITES.entries())for(const [opt,share] of [[{ventDays:Infinity,diffusivity600:0},1],[{ventDays:Infinity},0],[{ventDays:1,sealingExponent:2},1],[{ventDays:.1},0]]){
 const initial=snapshot(1585).hydrology.sites[i],m=S.configure(HYDROLOGY_SITES[geo.id],opt);let state=S.startFrozen(initial,m,share);
 for(let d=0;d<30;d++)for(let k=0;k<8;k++){
  const h=snapshot(1585+d+(k+.5)/8).hydrology.sites[i],out=S.advanceFrozen(state,{tC:h.diagnostics.localTempC,pMbar:h.diagnostics.localPressureMbar},m,10800),b=out.budget;
  const flows=[{from:'surface',to:'vapor',kg:b.surfaceSublimationKg},{from:'vapor',to:'surface',kg:b.surfaceDepositionKg},
   {from:'buried',to:'vapor',kg:b.buriedSublimationKg},{from:'vapor',to:'buried',kg:b.buriedDepositionKg},{from:'vapor',to:'exported',kg:b.exportedVaporKg}];
  const en=auditEnergyJ(heatS(state,m),heatS(out.state,m),{internal:[...flows.map(f=>({from:f.from,to:f.to,J:f.kg*2834000})),
    {from:'surface',to:'buried',J:b.downHeatMJ*1e6},{from:'buried',to:'surface',J:b.upHeatMJ*1e6}],
    boundary:[{channel:'prescribed V6 boundary',store:'surface',inJ:b.boundaryInMJ*1e6,outJ:b.boundaryOutMJ*1e6}]},
    {allowedBoundary:['prescribed V6 boundary']});
  observe(auditWaterKg(massS(state),massS(out.state),flows),en);state=out.state;
 }
 if(opt.ventDays===Infinity)assert.equal(state.trapKg,0);if(opt.diffusivity600===0)assert.equal(state.iceBuriedKg,initial.ice);
 exportKg.push({site:geo.id,share,settings:{...opt,ventDays:Number.isFinite(opt.ventDays)?opt.ventDays:null},after30d:state.trapKg});
}
const current=snapshot(44.824671875);
assert.throws(()=>S.startFrozen(current.hydrology.sites[1],S.configure(HYDROLOGY_SITES.hellas),1),'current wet Hellas outside frozen scope');
const formula={fayalite:{atoms:{Fe:2,Si:1,O:4},charge:0},acidH:{atoms:{H:1},charge:1},counterionCl:{atoms:{Cl:1},charge:-1},releasedFeII:{atoms:{Fe:1},charge:2},releasedSilicic:{atoms:{H:4,Si:1,O:4},charge:0}};
const stoich={fayalite:-1,acidH:-4,releasedFeII:2,releasedSilicic:1};const chem=[];
for(const [i,geo] of SITES.entries())for(const options of [{},{enabled:false},{opening:{acidMol:0}},{opening:{fayaliteMol:0}}]){
 let s=C.begin(options.opening);const begin=structuredClone(s);
 for(const d of [0,43,44.824671875,50,100,365,687,1585]){
  const input=C.fromView(snapshot(d),geo.id),v=C.advance(s,input,3600,options);
  const a=auditMoles(s,v.state,formula,[{id:'finite acid dissolution',stoich,extentMol:v.extentMol}]);
  maxima.chemMol=Math.max(maxima.chemMol,a.maxStoreErrorMol,a.maxAtomOrChargeErrorMol);rows++;
  assert.equal(v.energyInJ,null);assert.equal(v.energyOutJ,null);assert.equal(v.deltaGJmol,null);
  assert.equal(v.liquidMassChangeKg,0);assert.equal(v.dryGasMassChangeKg,0);assert.equal(v.affectedCanonicalState,false);
  if(!input.liquidKg||options.enabled===false||options.opening)assert.equal(v.extentMol,0);
  s=v.state;
 }
 if(options.enabled===false||options.opening)assert.deepEqual(s,begin);
 chem.push({site:geo.id,options,releasedFeIIMol:s.releasedFeII});
}
console.log(JSON.stringify({checkedSteps:rows,maxima,diurnal:'Independent replay 18 day-closing cases per region across layouts; gross latent phase and per-layer energy; exact disabled full-day endpoint.',subsurface:{after30dayExportKg:exportKg},chemistry:{releasedFeIIMol:chem,energy:'unknown/null; NO-GO coupling'},disclaimer:'Passing algebra in finite hypothetical domains does not prove a global energy source, actual geometry or chemical availability.'},null,2));
