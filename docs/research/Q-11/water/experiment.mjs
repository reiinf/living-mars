import {readFile,writeFile,access} from 'node:fs/promises';import {createHash} from 'node:crypto';
import {resolve} from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';
import {transport,DAY,L,AREA} from './transport.mjs';
import {observations,scorePfs,observationSha} from './score.mjs';
const arg=process.argv.slice(2);
async function first(paths){for(const p of paths){try{await access(p);return p;}catch{}}throw Error('missing frozen input');}
const q10=await first([new URL('../../Q-10/water/',import.meta.url),new URL('../Q-10/water/',import.meta.url),new URL('../mars-live-0919/docs/research/Q-10/water/',import.meta.url)]);
const {C,genesis,measure,orbit,step}=await import(new URL('water.mjs',q10));
const {useCover}=await import(new URL('cover.mjs',q10)), mask=useCover();
const fields=observations(genesis().cells,new URL('inputs/h2o_ls_lat.tab',q10));
const configs={
 persistence:null, Q10:'q10',Q10mask:'q10mask',noMix:{KAphelion:0,KPerihelion:0,Ueq:0},
 slow:{KAphelion:5e5,KPerihelion:5e5,Ueq:0},seasonal:{Ueq:0}, pairedWeak:{Ueq:.03},pairedStrong:{Ueq:.12}};
const cut=[1,3,20],modes={};
function advance(s,config,driver={},dt=1){
 const midLs=orbit(s.age+dt/2,driver.ls0??0).ls;
 // For Q10 regression preserve its independent 35-day transfer and seasonal geometry.
 const prev=s.edgeCrossingKg;
 step(s,dt,{...driver,...(config==='q10mask'?{cover:mask(s.age+dt/2)}:{})});
 if(config==='q10'||config==='q10mask'){const x=s.edgeCrossingKg-prev;return {eqN:Math.max(0,x),eqS:Math.max(0,-x),maxFlux:Math.abs(x)/dt/DAY};}
 const tr=transport(s.cells.map(c=>c.air),s.cells.map(c=>c.A),s.cells.map(c=>c.lat),midLs,dt*DAY,{...config,Pdry:driver.dryPa??636});
 s.cells.forEach((c,j)=>c.air=tr.airMass[j]);return tr;
}
function modern(config,dt=1,years=20){
 const s=genesis({transport:typeof config==='string'}),reports={};let maxError=0;
 for(let y=1;y<=years;y++){
  const acc=s.cells.map(()=>Array(72).fill(0)),n=Array(72).fill(0),phaseFlux=Array.from({length:4},()=>({northKg:0,southKg:0}));
  let airMean=0,airMin=Infinity,airMax=0,maxFlux=0,nSteps=Math.round(C.year/dt);
  for(let k=0;k<nSteps;k++){
    const ls=orbit(s.age+dt/2).ls,w=advance(s,config,{},dt),season=Math.floor(ls/90),m=measure(s);
    phaseFlux[season].northKg+=w.eqN;phaseFlux[season].southKg+=w.eqS;maxFlux=Math.max(maxFlux,w.maxFlux);
    maxError=Math.max(maxError,Math.abs(m.mobileErrorKg));airMean+=m.airKg/nSteps;airMin=Math.min(airMin,m.airKg);airMax=Math.max(airMax,m.airKg);
    const j=Math.floor(orbit(s.age).ls/5);n[j]++;s.cells.forEach((c,i)=>{const W=c.air/c.A;acc[i][j]+=W*1000*610/(636+C.g*W);});
  }
  if(cut.includes(y))reports[y]={score:scorePfs(acc.map(v=>v.map((q,j)=>q/n[j])),s.cells,fields),phaseFlux,meanKg:airMean,minKg:airMin,maxKg:airMax,peakFaceKgS:maxFlux,closedMassErrorKg:maxError};
 }
 return reports;
}
for(const [id,config] of Object.entries(configs))if(config!==null)modes[id]=modern(config);
modes.pairedWeakHalf=modern(configs.pairedWeak,.5,3);
const frozen=arg.find(x=>!x.startsWith('--'))??process.env.MARS_ROOT??fileURLToPath(await first([new URL('../../frozen-v8/',import.meta.url),new URL('../frozen-v8/',import.meta.url),new URL('../mars-q11-release/docs/research/frozen-v8/',import.meta.url)]));
const sha=JSON.parse(await readFile(resolve(frozen,'sha256.json')));for(const [f,h] of Object.entries(sha)){if(createHash('sha256').update(await readFile(resolve(frozen,f))).digest('hex')!==h)throw Error('not frozen VIII '+f);}
const {createWorld}=await import(pathToFileURL(resolve(frozen,'src/world.js')).href);const world=createWorld(JSON.parse(await readFile(resolve(frozen,'data/world.json'))));
const set={Q10:genesis(),transport:genesis({transport:false}),noStrike:genesis({transport:false})},ages=[1,60,180,365,687,1374,6870],markers={};
for(let d=1;d<=ages.at(-1);d++){
 const v=world.sample(world.epoch+(d-.5)*DAY*1000),g=v.atmosphere.diagnostics,
  driver={dryPa:v.pressure*100,dryMolarKg:g.meanMolarMass*.001,pCO2Pa:g.species.co2.partialMbar*100,deltaK:v.temp+63,ls0:28.43689014807569};
 for(const [id,s] of Object.entries(set))if(!s.invalid){try{advance(s,id==='Q10'?'q10':configs.pairedWeak,id==='noStrike'?{ls0:driver.ls0}:driver);}
 catch(e){if(!String(e.message).startsWith('ice-only experiment'))throw e;s.invalid={day:d,reason:e.message};}}
 if(ages.includes(d))markers[d]={VIII:{T_C:v.temp,pressureMbar:v.pressure,localWater:v.hydrology.sites.map(x=>({ice:x.ice,liquid:x.liquid,vapor:x.vapor}))},...Object.fromEntries(Object.entries(set).map(([k,s])=>[k,s.invalid||measure(s)]))};
}
const result={schema:'q11-meridional-transport-v1',provenance:{q10:PFSsha(),v8:sha['data/world.json'],commit:'07918cf526273149ae6f79199d6674e51861ac09',transportOnly:true},
 configs,modern:modes,shadowVIII:{notes:'Dry driver frozen VIII. Same finite water as Q10, no gas/heat feedback, no additional source or simulation timeline. noStrike is modern control aligned phase, not alternative live history.',markers}};
function PFSsha(){return observationSha;}
const out=JSON.stringify(result,null,2)+'\n';if(arg.includes('--write'))await writeFile(new URL('transport-results.json',import.meta.url),out);else process.stdout.write(out);
