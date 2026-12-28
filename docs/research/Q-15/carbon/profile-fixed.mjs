import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {project,Q11,surfaceState,angularAlbedo} from './solver.mjs';import {getRows} from './fixed-budget.mjs';import {makePrepare,sourceSHA} from './adapter.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),src=[path.join(here,'../dust/weights.mjs'),path.join(here,'../mars-q15-dust/weights.mjs')].find(x=>fs.existsSync(x));
const {dustWeights,dataSHA,sampleSensitivity}=await import(pathToFileURL(src).href);
const {bands,columns,priorSHA}=await import(pathToFileURL(path.join(project,'docs/research/Q-14/carbon/fixed.mjs')).href);
const {observedOptics}=await import(pathToFileURL(path.join(project,'docs/research/Q-12/carbon/observed-optics.mjs')).href);
const {geometry,sun}=Q11,rows=getRows(),prepare=makePrepare(),o=observedOptics(),maxLsGap=.35;
const ref=JSON.parse(fs.readFileSync(path.join(project,'docs/research/Q-14/carbon/attribution-sw.json'),'utf8')).results.baseline;
const fixedFile=['same-state.json','same-state.json.gz'].map(s=>path.join(here,s)).find(p=>fs.existsSync(p));
// Source is q15 pure-transfer baseline; all profile differences isolated, keeping
// total optical depth, solar input, surface, T and mass strictly identical.
const {gunzipSync}=await import('node:zlib'),fixed=JSON.parse(fixedFile.endsWith('.gz')?gunzipSync(fs.readFileSync(fixedFile)):fs.readFileSync(fixedFile));if(fixed.sourceVerticalSHA!==sourceSHA)throw Error('wrong transfer reference');
const cases={strict:['strict','weights'],conditional:['conditional','weights'],conditionalNoLowerExtension:['conditional','weightsExt0'],conditionalDoubledLowerExtension:['conditional','weightsExt2']};
const names=Object.keys(cases),out=Object.fromEntries(names.map(k=>[k,{coveredDays:new Set(),coveredBands:new Set(),nDayBands:0,measurementMatchedExactly:0,incident:0,delta:[0,0,0,0],maxLocal:[0,0,0,0],lowerMin:1,lowerMax:0,extrapolated:[]}]));
let allI=0,nEval=0;
for(let j=1;j<rows.length;j++){
 const r=rows[j],p0=rows[j-1],s=geometry(j+.5,'modern'),I=sun(bands,j,'modern',1);
 for(let i=0;i<bands.length;i++){
  const g=bands[i],ls=r[1],incoming=I.S[i];allI+=g.w*incoming;if(incoming===0)continue;
  const strict=dustWeights({lat:g.lat,ls,kind:'strict',my:32,node:'afternoon',maxLsGap});
  const cond=dustWeights({lat:g.lat,ls,kind:'conditional',my:32,node:'afternoon',maxLsGap});
  if(!strict.known&&!cond.known)continue;
  const col={...columns[i],m:p0[3+4*i+3]},A=angularAlbedo(surfaceState(g,col,ls)),
  dust=o.fn({ls,lat:g.lat,pMbar:p0[2]*g.pFactor}).dust;
  const run=weights=>prepare({band:g,declinationRad:s.decl,Snormal:s.S,layers:weights.map(w=>({tauVis:w*dust.vis,omega:dust.ssa,g:dust.g})),normalizeTo:incoming})(A);
  const old=run(dust.weights),val=x=>[x.reflected,x.surfaceAbsorbed,...x.layerAbsorbed],oldV=val(old);
  for(const [k,[kind,key]] of Object.entries(cases)){
   const z=kind==='strict'?strict:cond;if(!z.known)continue;
   const w=z[key],result=run(w),v=val(result),n=out[k],d=v.map((x,j)=>x-oldV[j]);
   if(Math.abs(d.reduce((a,b)=>a+b,0))>1e-8)throw Error('profile redistribution fails energy closure');
   n.coveredDays.add(j);n.coveredBands.add(i);n.nDayBands++;n.measurementMatchedExactly+=z.date.distance===0?1:0;n.incident+=g.w*incoming;n.lowerMin=Math.min(n.lowerMin,w[0]);n.lowerMax=Math.max(n.lowerMax,w[0]);n.extrapolated.push(z.medianExtrapolated);
   for(let z=0;z<4;z++){n.delta[z]+=g.w*d[z];n.maxLocal[z]=Math.max(n.maxLocal[z],Math.abs(d[z]));}
   nEval++;
  }
 }
}
const full=fixed.results.new,b=[full.reflected,full.surface,full.lower,full.upper],mean=x=>x.reduce((a,b)=>a+b,0)/x.length;
const results=Object.fromEntries(names.map(k=>{
 const v=out[k],d=v.delta.map(x=>x/(rows.length-1));return[k,{days:[...v.coveredDays].map(j=>({day:j+1,ls:rows[j][1]})),latitudeBands:[...v.coveredBands].map(i=>bands[i].lat).sort((a,b)=>a-b),nDayBands:v.nDayBands,measurementMatchedExactly:v.measurementMatchedExactly,insolationCoverage:v.incident/allI,annualEquivalentSparseDeltaWm2:d,annualEquivalentSparseTotalWm2:b.map((x,i)=>x+d[i]),localNormalizedDeltaPerIncident:v.incident?v.delta.map(x=>x/v.incident):null,maxLocalAbsDeltaWm2:v.maxLocal,lowerOpticalWeightRange:v.nDayBands?[v.lowerMin,v.lowerMax]:null,meanMedianLowerExtrapolated:v.nDayBands?mean(v.extrapolated):null}];
}));
console.log(JSON.stringify({sourceSHA:priorSHA,verticalSHA:sourceSHA,profileDataSHA:dataSHA,profileSourceSHA:createHash('sha256').update(fs.readFileSync(src)).digest('hex'),method:'Only source MY32 afternoon profile-shape observations, same optical MY26 total; 0.35° Ls distance allows nearest model daily midpoint, compared to uniform peer adding solver. No seasonal interpolation, known local samples only, elsewhere EXACT fallback 50/50. IR relative extinction shape used conditionally at visible wavelengths; not true observed daily climate or global profile. Four frozen variants differ solely in supported lower extension, none selected by climate output.',maxLsGap,nEval,order:['reflected','surface','lower','upper'],referenceFullSameState:b,referenceSampleSensitivity:{strict:sampleSensitivity({my:32,kind:'strict'}),conditional:sampleSensitivity({my:32,kind:'conditional'})},results},null,2));
