import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gzipSync,gunzipSync} from 'node:zlib';
import {project,Q11,init3,step3} from './solver.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),q15=path.join(project,'docs/research/Q-15'),q12=path.join(project,'docs/research/Q-12');
const {canonicalQ,mola}=await import(pathToFileURL(path.join(project,'docs/research/Q-11/carbon/run.mjs')).href),{warmState,attachState,physicalState}=await import(pathToFileURL(path.join(q15,'carbon/driver.mjs')).href),{makePrepare,sourceSHA:verticalSHA}=await import(pathToFileURL(path.join(q15,'carbon/adapter.mjs')).href),{observedOptics}=await import(pathToFileURL(path.join(q12,'carbon/observed-optics.mjs')).href);
const get=f=>JSON.parse(f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f)),find=(...p)=>p.find(x=>p&&fs.existsSync(x)),sha=f=>createHash('sha256').update(f).digest('hex');
const prior=get(find(path.join(q15,'carbon/climate.json.gz'),path.join(q15,'carbon/climate.json'))),q=prior.rows.verticalSW;
if(prior.sourceVerticalSHA!==verticalSHA)throw Error('wrong Q15 vertical source');
const common={legacySW:null,directional:true,spectral:true,opticalLag:true,angularSurface:true};
const warm=warmState({...common,spectral:false,optics:observedOptics().fn},4);if(warm.sha256!==q.openingDigest)throw Error('not exact Q15 opening');
const s=init3(mola,{...canonicalQ,co2:2.83e16/Q11.KG},{...common,optics:observedOptics().fn,opticsTag:'Exact Q12 MY26 observed + explicit .5 fallback',solarOperatorTag:'Q15 compact 8-table 6.5e-1 HG minimum mu=.01 old fallback',prepareSolar:makePrepare(),orbit:'modern'});
attachState(s,{...warm,solarCache:new Map()});
const series=[],daily=[];let openingYear=null;
for(let j=0;j<3*Q11.YEAR;j++){
 if(j===2*Q11.YEAR){openingYear=physicalState(s);s.c.traceBudget=true;}
 const ls=step3(s);if(j<2*Q11.YEAR)continue;
 const row=[j-2*Q11.YEAR+1,ls,Q11.sumQ(s.q),...s.bands.flatMap((b,i)=>[s.cols[i].T[0],...s.layer[i],s.cols[i].m])];
 series.push(row.map(v=>Number(v).toFixed(6)).join(','));
 daily.push({day:row[0],ls,dryP:row[2],bands:s.traceRows});
}
const header=['model_day','midstep_Ls_deg','PdryMbar',...s.bands.flatMap(b=>['groundK','lowerK','upperK','CO2iceKgM2'].map(k=>k+'_'+b.lo+'_'+b.hi))],csv=header.join(',')+'\n'+series.join('\n')+'\n';
const digest=sha(csv);if(digest!==q.seriesSHA256)throw Error('instrumentation must reproduce identical original Q15 output: '+digest);
const raw=JSON.stringify({method:'Diagnostic replay; Q16 derivative writes per-band final converged flux only; Q15 identical equations and same initial state. All W/m² into named storage unless signed below; latent positive condensation, sensible ground→air positive, conv lower→upper positive, conduction ground surface→deeper positive. dGround includes all soil layers.',sourceSeriesSHA:digest,sourceVerticalSHA:verticalSHA,openingSHA:warm.sha256,openingLastYearSHA:sha(JSON.stringify(openingYear)),openingLastYear:openingYear,bands:s.bands.map((g,i)=>({lat:g.lat,lo:g.lo,hi:g.hi,w:g.w,pFactor:g.pFactor,groundC:Array.from(s.cols[i].C),groundK:Array.from(s.cols[i].K)})),daily,closing:physicalState(s),energy:{maxClosure:s.maxClosure,maxLocal:s.maxLocal,maxMass:s.maxME,fallbackFraction:s.solarFallbackEnergy/s.solarInputEnergy}})+'\n';
const out=path.join(here,'local-ledger.json.gz');fs.writeFileSync(out,gzipSync(raw));
console.log(JSON.stringify({sourceSeriesSHA:digest,openingSHA:warm.sha256,sourceVerticalSHA:verticalSHA,localLedgerSHA:sha(raw),compressedBytes:fs.statSync(out).size,steps:daily.length,localCount:daily.length*s.N,energy:{maxClosure:s.maxClosure,maxLocal:s.maxLocal,maxMass:s.maxME}},null,2));
