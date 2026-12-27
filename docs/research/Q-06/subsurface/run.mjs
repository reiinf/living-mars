import {resolve,dirname} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {readFileSync,existsSync} from 'node:fs';
import {configure,startFrozen,advanceFrozen,emptyBudget,mass,energy,poreBounds,MY} from './subsurface.mjs';
const dir=dirname(fileURLToPath(import.meta.url));
const root=process.env.LIVING_MARS_ROOT??[resolve(dir,'../../Q-07/living-mars'),resolve(dir,'../living-mars'),resolve(dir,'../../..'),resolve(dir,'../../../..')].find(x=>existsSync(resolve(x,'src/world.js')));
if(!root)throw Error('Set LIVING_MARS_ROOT');
const dyn=x=>import(pathToFileURL(resolve(root,x)).href);
const {createWorld,DAY,SITES}=await dyn('src/world.js'),{HYDROLOGY_SITES}=await dyn('src/hydrology.js');
const spec=JSON.parse(readFileSync(resolve(root,'data/world.json')));
export const ids=SITES.map(x=>x.id), endOfHeat=1585;
export const cases=Object.freeze({
  'surface-closed':[{ventDays:Infinity,diffusivity600:3e-4,sealingExponent:0},0],
  'surface-vent':[{ventDays:1,diffusivity600:3e-4,sealingExponent:0},0],
  'buried-open-closed':[{ventDays:Infinity,diffusivity600:3e-4,sealingExponent:0},1],
  'buried-open-vent':[{ventDays:1,diffusivity600:3e-4,sealingExponent:0},1],
  'buried-self-sealed-vent':[{ventDays:1,diffusivity600:3e-4,sealingExponent:2},1],
  'buried-self-sealed-closed':[{ventDays:Infinity,diffusivity600:3e-4,sealingExponent:2},1],
  'buried-short-sealed-vent':[{ventDays:1,diffusivity600:3e-4,sealingExponent:2,sealResistanceFraction:.05},1],
  'buried-dry-wind':[{ventDays:.1,diffusivity600:3e-4,sealingExponent:0},1],
  'surface-dry-wind':[{ventDays:.1,diffusivity600:3e-4,sealingExponent:0},0],
  'buried-more-porous-vent':[{ventDays:1,diffusivity600:3e-4,sealingExponent:2,porosity:.6},1],
  'buried-high-conductance-vent':[{ventDays:1,diffusivity600:3e-4,sealingExponent:2,thermalConductivity:.2},1],
  'buried-weak-perm-vent':[{ventDays:1,diffusivity600:2e-5,sealingExponent:0},1],
  'buried-thin-cover-vent':[{ventDays:1,diffusivity600:3e-4,lidDepthM:.02,sealingExponent:0},1],
  'buried-ice-conduction-vent':[{ventDays:1,diffusivity600:3e-4,sealingExponent:2,iceThermalFeedback:true},1],
  'buried-50pct-vent':[{ventDays:1,diffusivity600:3e-4,sealingExponent:2},.5],
  'buried-no-diffusion':[{ventDays:Infinity,diffusivity600:0,sealingExponent:0},1]
});
export function snapshots(age=45){
  let w=createWorld(spec),s=w.sample(w.epoch+age*DAY);return Object.fromEntries(ids.map((id,i)=>{
   const x=s.hydrology.sites[i];return [id,{ice:x.ice,liquid:x.liquid,vapor:x.vapor,groundTempC:x.groundTempC,tC:x.diagnostics.localTempC,pMbar:x.diagnostics.localPressureMbar}];}));
}
export function forcing(endDays){
  const w=createWorld(spec),rows=[];
  for(let d=endOfHeat;d<=endOfHeat+endDays;d++){
   const s=w.sample(w.epoch+d*DAY);rows.push(s.hydrology.sites.map(x=>({ice:x.ice,liquid:x.liquid,vapor:x.vapor,groundTempC:x.groundTempC,tC:x.diagnostics.localTempC,pMbar:x.diagnostics.localPressureMbar})));
  }
  return rows;
}
const accumulation=(b,step)=>{for(const k in b){if(k.startsWith('max')||k.endsWith('ResidualKg')||k.endsWith('ResidualMJ'))b[k]=Math.max(b[k],Math.abs(step[k]));else b[k]+=step[k];}};
export function replay(rows,settings,buriedShare,n=4){
 const end=rows.length-1,results={},dt=86400/n;
 if(!Number.isInteger(n)||n<1||n>96)throw Error('Bad step count');
 for(let k=0;k<ids.length;k++){
   const id=ids[k],m=configure(HYDROLOGY_SITES[id],settings),start=startFrozen(rows[0][k],m,buriedShare),b=emptyBudget();let s=start;
   const milestones=new Set([MY,5*MY,10*MY,end]),a={model:m,opening:start,startMassKg:mass(start),summaries:{},minBuriedIceKg:start.iceBuriedKg,
    maxBuriedC:start.buriedC,minBuriedC:start.buriedC,iceDepletedHalfDay:null,allIceBelowOnePctDay:null,maxMassErrorKg:0,maxEnergyErrorMJ:0};
   for(let d=1;d<=end;d++){
     for(let j=1;j<=n;j++){
       const f=(j-.5)/n,x0=rows[d-1][k],x1=rows[d][k];
       const fBoundary={tC:x0.tC+(x1.tC-x0.tC)*f,pMbar:x0.pMbar+(x1.pMbar-x0.pMbar)*f};
       const v=advanceFrozen(s,fBoundary,m,dt);s=v.state;accumulation(b,v.budget);
       a.minBuriedIceKg=Math.min(a.minBuriedIceKg,s.iceBuriedKg);a.maxBuriedC=Math.max(a.maxBuriedC,s.buriedC);a.minBuriedC=Math.min(a.minBuriedC,s.buriedC);
       if(start.iceBuriedKg>0&&s.iceBuriedKg<=start.iceBuriedKg*.5&&a.iceDepletedHalfDay===null)a.iceDepletedHalfDay=d-1+j/n;
       if(s.iceBuriedKg+s.iceSurfaceKg<a.startMassKg*.01&&a.allIceBelowOnePctDay===null)a.allIceBelowOnePctDay=d-1+j/n;
       a.maxMassErrorKg=Math.max(a.maxMassErrorKg,Math.abs(mass(s)-a.startMassKg));
       a.maxEnergyErrorMJ=Math.max(a.maxEnergyErrorMJ,Math.abs(energy(s,m)-energy(start,m)-b.boundaryInMJ+b.boundaryOutMJ));
     }
     if(milestones.has(d))a.summaries[d]={state:s,budget:{...b}};
   }
   a.final=s;a.budget=b;results[id]=a;
 }
 return results;
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url){
 const years=+(process.argv[2]??10),n=+(process.argv[3]??4),wanted=process.argv[4]?.split(','),rows=forcing(years*MY);
 const fresh=snapshots(45),bounds=Object.fromEntries(ids.map(id=>[id,{snapshot:fresh[id],...poreBounds(fresh[id])}]));
 const result={version:'0.9.13',startDay:endOfHeat,years,stepsPerEarthDay:n,bounds,results:{}};
 for(const [name,[o,s]] of Object.entries(cases))if(!wanted||wanted.includes(name))result.results[name]=replay(rows,o,s,n);
 console.log(JSON.stringify(result,null,2));
}
