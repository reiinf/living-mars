// Cost of only the local integration loop; never include weather/file IO, no browser-FPS claim.
import fs from 'node:fs';
import {performance} from 'node:perf_hooks';
import {cpus} from 'node:os';
import {createWorld,DAY,SITES} from '../../frozen-v8/src/world.js';
import {stepHydrologyTimed} from '../../../../src/hydrology.js';
import {stepHydrologyCoupled} from '../../../../src/hydrology-coupled.js';
const spec=JSON.parse(fs.readFileSync(new URL('../../frozen-v8/data/world.json',import.meta.url)));
const w=createWorld(spec),epoch=w.epoch;
const fields=s=>({ice:s.ice,liquid:s.liquid,vapor:s.vapor,groundTempC:s.groundTempC});
function fixtures(start,n){
 let initial;const E=[];
 for(let d=start;d<start+n;d++){
  const z=w.sample(epoch+d*DAY);if(d===start)initial=z.hydrology.sites.map(fields);
  E.push(z.daily.regions.map((r,j)=>({siteId:SITES[j].id,localTempC:r.localTemp,pressureMbar:r.localPressureMbar,liquidus:'bodnar-1993'})));
 }
 return {initial,E};
}
const modes={old24:[stepHydrologyTimed,86400],old3:[stepHydrologyTimed,10800],old45m:[stepHydrologyTimed,2700],q23day:[stepHydrologyCoupled,86400],q23_6h:[stepHydrologyCoupled,21600]};
function count(f,id){const [fn,dt]=modes[id],states=f.initial.map(s=>({...s})),t=performance.now();
 for(const E of f.E)for(let k=0;k<3;k++)for(let j=0;j<86400/dt;j++)states[k]=fn(states[k],E[k],dt).state;
 const ms=performance.now()-t; return {ms,checksum:states.reduce((a,s)=>a+s.vapor+s.liquid,0)};
}
const out={node:process.version,platform:process.platform,arch:process.arch,cpuLabel:cpus()[0].model,scope:'per sample: three scenario sites over 300 complete Earth days, local integration only; not browser, not atmospheric forcing construction, not GPU rendering',intervals:{}};
for(const [name,start] of [['warmingAndMelting',0],['longCold',5000]]){
 const f=fixtures(start,300),names=Object.keys(modes),res=Object.fromEntries(names.map(k=>[k,[]])),sums={};for(const id of names)count(f,id);
 for(let i=0;i<7;i++)for(let j=0;j<names.length;j++){
  const k=names[(i+j)%names.length],r=count(f,k);res[k].push(r.ms);sums[k]=r.checksum;
 }
 out.intervals[name]=Object.fromEntries(names.map(id=>[id,{medianMsPer300DaysAllThree:[...res[id]].sort((a,b)=>a-b)[3],replicates:res[id],checksum:sums[id]}]));
}
console.log(JSON.stringify(out,null,2));
