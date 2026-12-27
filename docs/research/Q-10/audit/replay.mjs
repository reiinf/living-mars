// Exact frozen world as forcing. O(1) memory rolling replay of chronology plus
// a few independent checks against createWorld.sample() in run.mjs.
import {readFileSync as read,existsSync} from 'node:fs';
import {createHash} from 'node:crypto';import {pathToFileURL,fileURLToPath} from 'node:url';
import {resolve,dirname,join} from 'node:path';import {drivingMbar,gateFactor,composition} from './audit.mjs';
function locate(){if(process.env.LIVING_MARS_ROOT)return resolve(process.env.LIVING_MARS_ROOT);const pinned=resolve(dirname(fileURLToPath(import.meta.url)),'../../frozen-v7');if(existsSync(join(pinned,'src/world.js')))return pinned;let p=dirname(fileURLToPath(import.meta.url));
  for(let i=0;i<8;i++){if(existsSync(join(p,'src/world.js')))return p;p=dirname(p);}throw Error('Set LIVING_MARS_ROOT to frozen 0.9.18 checkout');}
export const root=locate();
export const hash=p=>createHash('sha256').update(read(join(root,p))).digest('hex');
export const spec=JSON.parse(read(join(root,'data/world.json')));
const mod=k=>import(pathToFileURL(join(root,'src/'+k+'.js')));
const [{createWorld,SITES,DAY},{resolvedAirStep},{openingColumn,localWaterStep},{openAtmosphere}]=await Promise.all(['world','airclimate','hydroclimate','atmosphere'].map(mod));
export {createWorld,SITES,DAY};
const reservoirs=['air','deep','bound','escaped'],Q=s=>Object.values(s).reduce((a,b)=>a+b,0);
const noise=(seed,day,i)=>{let n=Math.imul(seed+day*101+i*113,0x45d9f3b);n=Math.imul(n^(n>>>16),0x45d9f3b);return ((n^(n>>>16))>>>0)/4294967296};
const weather=(d)=>.88+.16*noise(spec.seed,d,4)+.04*Math.sin(d*.27);
const water=col=>col.ice+col.vapor+col.liquid;
export function runBranch(name,{exponent=0,impact=true,globalDry=false,co2Curve=false,horizon=36525,at=[0,1,7,45,75,365,687,1585,3652,36525]}={}){
 if(!Number.isInteger(horizon)||horizon<0||horizon>36525)throw Error('invalid model age');
 const c={...spec.chapters[0]},base=spec.geology;
 if(!impact){c.volatiles=0;c.heat=0;}
 const P0=spec.genesis.pressureMbar,temp0=spec.genesis.temperatureC;
 let s={day:0,pressure:P0,temp:temp0,oxygenMbar:P0*.0013,geology:{gas:base.gasMbarEq,heat:base.heatDegreeEq},
   gasState:openAtmosphere(P0,P0*.0013,base.gasMbarEq),sites:SITES.map((g)=>({water:0,life:0,complexity:0,settled:false,column:openingColumn({water:0,life:0,complexity:0},g,0,temp0)}))};
 const keys=Object.keys(s.gasState.air),sumKind=(state,k)=>reservoirs.reduce((p,r)=>p+state[r][k],0);
 const initial=Object.fromEntries(keys.map(k=>[k,sumKind(s.gasState,k)])),initialWater=s.sites.map(x=>water(x.column)),
  stats={maxDryMassResidualMbarEq:0,maxSpeciesResidualMbarEq:0,maxLocalWaterResidualKgM2:0,
   maxCumulativeHeatResidualDegreeEq:0,maxHeatResidualByStepDegreeEq:0,maxAirPartialResidualMbar:0,
   minStock:Infinity,noNewLife:true,totalHeatReleasedDegreeEq:0,maxLiquidKgM2:[0,0,0],
   firstOutsidePoreThreshold:[null,null,null],heatDrainedDay:null};
 let rows=[],firstDayReleased=0;const ages=new Set(at);
 function record(){const gas=s.gasState,air=composition(gas.air);
   stats.maxAirPartialResidualMbar=Math.max(stats.maxAirPartialResidualMbar,Math.abs(s.oxygenMbar-air.partials.o2),Math.abs(s.pressure-air.weight));
   const dry=reservoirs.reduce((v,r)=>v+Q(gas[r]),0);
   stats.maxDryMassResidualMbarEq=Math.max(stats.maxDryMassResidualMbarEq,Math.abs(dry-P0-base.gasMbarEq));
   for(const k of keys)stats.maxSpeciesResidualMbarEq=Math.max(stats.maxSpeciesResidualMbarEq,Math.abs(sumKind(gas,k)-initial[k]));
   stats.minStock=Math.min(stats.minStock,...reservoirs.flatMap(r=>Object.values(gas[r])),s.geology.heat);
   for(let i=0;i<3;i++){const x=s.sites[i],col=x.column;
     stats.noNewLife&&=x.life===0;stats.maxLocalWaterResidualKgM2=Math.max(stats.maxLocalWaterResidualKgM2,Math.abs(water(col)-initialWater[i]));
     stats.maxLiquidKgM2[i]=Math.max(stats.maxLiquidKgM2[i],col.liquid);
     if(stats.firstOutsidePoreThreshold[i]===null&&x.water>=.025)stats.firstOutsidePoreThreshold[i]=s.day;
   }
   stats.maxCumulativeHeatResidualDegreeEq=Math.max(stats.maxCumulativeHeatResidualDegreeEq,Math.abs(stats.totalHeatReleasedDegreeEq+s.geology.heat-base.heatDegreeEq));
   if(ages.has(s.day)) rows.push({age:s.day,tempC:s.temp,pMbar:s.pressure,pCO2:air.partials.co2,pO2:s.oxygenMbar,
      boundO2Q:gas.bound.o2,escapedDryQ:Q(gas.escaped),deepQ:s.geology.gas,heatDegreeEq:s.geology.heat,
      liquidKgM2:s.sites.map(x=>x.column.liquid),mineralCapacityQ:.02});
 }
 record();for(let d=1;d<=horizon;d++){
  const drive=drivingMbar(s.geology.gas,base.gasMbarEq,exponent);const cEff={...c,volatiles:exponent?c.volatiles*gateFactor(s.pressure,drive):c.volatiles};
  const sourceState=globalDry?{...s,sites:[{water:0}]}:s;
  const a=resolvedAirStep(sourceState,cEff,weather(d),base);
  if(co2Curve){const pc=a.greenhouseCO2Mbar,pr=6.36*.955,b=Math.min(100,Math.max(6,pc)),
    te=(586.2*.75/4/5.670374419e-8)**.25,gray=m=>te*(1+.75*.004*(100*m)**.4551)**.25,
    target=gray(b)-gray(pr)+.017*(pc-b);
    a.temp=s.temp+a.heatSupply+target*(.012*weather(d))+a.cooling;
  }
  const h=Math.max(0,s.geology.heat-a.heatSupply);
  if(d===1)firstDayReleased=a.volatiles;if(stats.heatDrainedDay===null&&s.geology.heat>0&&h===0)stats.heatDrainedDay=d;
  stats.totalHeatReleasedDegreeEq+=a.heatSupply;
  stats.maxHeatResidualByStepDegreeEq=Math.max(stats.maxHeatResidualByStepDegreeEq,Math.abs((s.geology.heat-h)-a.heatSupply));
  const sites=s.sites.map((old,i)=>{const x=localWaterStep(old,SITES[i],s.day,s.temp,a.temp,a.pressure,a.meanMolarMass,'bodnar-1993');
    return {water:x.water,life:x.life,complexity:x.complexity,settled:x.settled,column:x.column};});
  s={day:d,temp:a.temp,pressure:a.pressure,oxygenMbar:a.oxygenMbar,gasState:a.gasState,escapeCarry:a.escapeCarry,geology:{gas:a.gasDiagnostics.totals.deep,heat:h},sites};
  record();
 }
 return {name,exponent,impact,globalDry,co2Curve,horizon,firstDayReleased,initialMassEqBySpecies:initial,initialWater,rows,stats};}

