import {readFileSync} from 'node:fs';
import {pathToFileURL,fileURLToPath} from 'node:url';
import {resolve} from 'node:path';
import {AREA,YEAR,makePair,validate,waterMass,advancePair,zeroBudget} from '../../../../src/cycles/water.js';
import {previewWaterPair,snapshotInput} from '../../../../src/cycles/water-preview.js';
const dir=fileURLToPath(new URL('.',import.meta.url));
const root=process.env.LIVING_MARS_ROOT??resolve(dir,'../../Q-07/living-mars');
if(!root)throw Error('Укажите LIVING_MARS_ROOT: нужен неизменённый checkout 0.9.11');
const dynamic=rel=>import(pathToFileURL(resolve(root,rel)).href);
const {createWorld,DAY,SITES}=await dynamic('src/world.js');
const {HYDROLOGY_SITES,stepHydrology}=await dynamic('src/hydrology.js');
const spec=JSON.parse(readFileSync(resolve(root,'data/world.json')));
if(spec.chapters[0].engine!=='climate-v6'||spec.genesis.temperatureC!==-63||spec.genesis.pressureMbar!==6.36)throw Error('Не эталонная V6');
export const SITE_IDS=SITES.map(s=>s.id);
export function previewAt(age,siteId,options){
  if(!Number.isFinite(age)||age<0||age>36525||!SITE_IDS.includes(siteId))throw Error('Unknown archive frame or region');
  const world=createWorld(spec),i=SITE_IDS.indexOf(siteId),site=SITES[i];
  const s=world.sample(world.epoch+age*DAY); // only this selected snapshot supplies the input
  return previewWaterPair({site,stepHydrology,profile:HYDROLOGY_SITES[siteId]},snapshotInput(s.age,s.hydrology.sites[i]),options);
}
export function canonicalForcing(days){
  if(!Number.isInteger(days)||days<0||days>36525)throw Error('Вне опубликованной истории');
  const w=createWorld(spec),arr=[];
  for(let d=0;d<=days;d++){
    const x=w.sample(w.epoch+d*DAY);
    arr.push(x.hydrology.sites.map(s=>({t:s.diagnostics.localTempC,p:s.diagnostics.localPressureMbar,
      groundTempC:s.groundTempC,ice:s.ice,liquid:s.liquid,vapor:s.vapor})));
  }
  return arr;
}
const selectors=[['v6-flat',{}],['flat-wind',{exchangeHours:6}],['slopes-no-wind',{tiltDeg:30}],
  ['slopes-240h',{tiltDeg:30,exchangeHours:240}],['slopes-6h',{tiltDeg:30,exchangeHours:6}],
  ['shade-6h',{tiltDeg:30,southVisible:.2,exchangeHours:6}],
  ['shade-small-source',{tiltDeg:30,southVisible:.2,exchangeHours:6,northInitialShare:.01}]];
const stocks=c=>c.map(x=>({ice:AREA*x.ice,liquid:AREA*x.liquid,vapor:AREA*x.vapor,temperatureC:x.groundTempC}));
const enthalpy=(c,p)=>AREA*c.reduce((s,x)=>s+p.heatCapacityMJ*x.groundTempC+.334*x.liquid+2.834*x.vapor,0);
const sums=(a,b)=>{for(const k in a)a[k]+=b[k];};
const keysToCompare=['ice','liquid','vapor','groundTempC'];
export function runBranch(rows,settings={},steps=1){
  if(!Number.isInteger(steps)||steps<1||steps>24)throw Error('Неверные подшаги');
  const opts=validate(settings),N=rows.length-1,dt=1/steps,current=[],results={},yr={},lifetime={};
  const milestones=new Set([0,30,44,47,60,68,88,179,365,687,1585,2061,6870,13740,N]);
  for(let i=0;i<3;i++){
    const id=SITES[i].id,r=rows[0][i];
    current[i]=makePair({ice:r.ice,liquid:r.liquid,vapor:r.vapor,groundTempC:r.groundTempC});
    const northShare=settings.northInitialShare??.5;
    if(!Number.isFinite(northShare)||northShare<0||northShare>1)throw Error('Invalid initial share');
    // Alternative spatial allocation of the SAME local initial ice mass. No change to
    // salt, gas, exposed areas or total enthalpy: both facets start at the same T.
    current[i][0].ice=r.ice*northShare/AREA;
    current[i][1].ice=r.ice*(1-northShare)/AREA;
    yr[id]=zeroBudget();lifetime[id]=zeroBudget();
    results[id]={initialKg:waterMass(current[i]),openingEnthalpyMJ:enthalpy(current[i],HYDROLOGY_SITES[id]),
      maxCumulativeEnergyErrorMJ:0,maxMassStepKg:0,maxEnergyStepMJ:0,maxEnergySplitMJ:0,
      maxCumulativeMassErrorKg:0,maxDifferenceFromV6:{kgM2:0,degC:0},firstLiquidEndDay:[null,null],
      firstBelowOnePctAllWaterDay:[null,null],everCondensedMinimumKg:current[i].map(x=>(x.ice+x.liquid)*AREA),history:{0:stocks(current[i])},annual:{}};
  }
  for(let d=1;d<=N;d++)for(let i=0;i<3;i++){
    const site=SITES[i],id=site.id,model={site,profile:HYDROLOGY_SITES[id],stepHydrology},out=results[id],r=rows[d][i],r0=rows[d-1][i];
    for(let n=1;n<=steps;n++){
      const f=n/steps,t=d-1+f;
      const {state,budget,massResidual,energyResidual,splitResidual}=advancePair(current[i],model,
        {t:r0.t+(r.t-r0.t)*f,p:r0.p+(r.p-r0.p)*f,day:t-.5*dt},opts,dt);
      sums(yr[id],budget);sums(lifetime[id],budget);
      current[i]=state;
      for(let j=0;j<2;j++){
        const x=state[j];
        if(x.liquid>=1e-6&&out.firstLiquidEndDay[j]===null)out.firstLiquidEndDay[j]=t;
        const opening=out.history[0][j],ownStartMass=opening.ice+opening.liquid+opening.vapor;
        if(AREA*(x.ice+x.vapor+x.liquid)<ownStartMass*.01&&out.firstBelowOnePctAllWaterDay[j]===null)out.firstBelowOnePctAllWaterDay[j]=t;
        out.everCondensedMinimumKg[j]=Math.min(out.everCondensedMinimumKg[j],AREA*(x.ice+x.liquid));
      }
      out.maxMassStepKg=Math.max(out.maxMassStepKg,Math.abs(massResidual));
      out.maxEnergyStepMJ=Math.max(out.maxEnergyStepMJ,Math.abs(energyResidual));
      out.maxEnergySplitMJ=Math.max(out.maxEnergySplitMJ,Math.abs(splitResidual));
      out.maxCumulativeEnergyErrorMJ=Math.max(out.maxCumulativeEnergyErrorMJ,
        Math.abs(enthalpy(state,model.profile)-out.openingEnthalpyMJ-lifetime[id].boundaryHeatMJ));
      out.maxCumulativeMassErrorKg=Math.max(out.maxCumulativeMassErrorKg,Math.abs(waterMass(state)-out.initialKg));
    }
    // Baseline comparison is meaningful for FLAT/isolated (and flat/equilibrated),
    // where both facets coincide with the original regardless of wind.
    for(const key of keysToCompare){
      const kind=key==='groundTempC'?'degC':'kgM2';
      for(const x of current[i])out.maxDifferenceFromV6[kind]=Math.max(out.maxDifferenceFromV6[kind],Math.abs(x[key]-r[key]));
    }
    if(milestones.has(d))out.history[d]=stocks(current[i]);
    if(d%YEAR===0){
      const y=d/YEAR;
      if([1,2,3,5,10,20,50,Math.floor(N/YEAR)].includes(y)){
        out.annual[y]={openingEarthDay:d-YEAR,closingEarthDay:d,flux:{...yr[id]},closing:stocks(current[i])};
      }
      yr[id]=zeroBudget();
    }
    if(d===N){out.final=stocks(current[i]);out.lifetime={...lifetime[id]};}
  }
  return results;
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url){
  const days=Number(process.argv[2]??(50*YEAR)),steps=Number(process.argv[3]??1),wanted=process.argv[4]?.split(',');
  if(wanted?.some(id=>!selectors.some(([k])=>k===id)))throw Error('Unknown case');
  const rows=canonicalForcing(days),cases={};
  for(const [id,settings] of selectors.filter(([id])=>!wanted||wanted.includes(id)))cases[id]={settings,results:runBranch(rows,settings,steps)};
  console.log(JSON.stringify({version:'0.9.11',clock:'model Earth days; display ×30 not in physics',days,steps,yearEarthDays:YEAR,unit:'kg on two 0.5 m² facets of each site',cases},null,2));
}
