import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
const here=path.dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(fs.existsSync),sha=b=>createHash('sha256').update(b).digest('hex');
const read=f=>{const b=f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f);return {b,j:JSON.parse(b)}};
const project=[process.env.MARS_Q15_ROOT,path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q14')].filter(Boolean).find(p=>fs.existsSync(path.join(p,'docs/research/Q-13/carbon/paired.json.gz')));
if(!project)throw Error('Missing published Q13 baseline');
const baseline=read(path.join(project,'docs/research/Q-13/carbon/paired.json.gz')),cf=find(['../carbon/climate.json.gz','../carbon/climate.json','../mars-q15-carbon/climate.json','../mars-q15-carbon/climate.json.gz'].map(p=>path.join(here,p))),f=read(cf),fixed=read(find(['../carbon/same-state.json.gz','../carbon/same-state.json','../mars-q15-carbon/same-state.json'].map(p=>path.join(here,p))));
const o=baseline.j.rows.spectral,n=f.j.rows.verticalSW,oldRO=baseline.j.RO.models.spectral,ro=f.j.RO.verticalSW;
if(f.j.parentCommit!=='7f9a7f1b7794d3690436bc1efb4332540f11a46f'||o.openingDigest!==f.j.openingSHA||n.openingDigest!==o.openingDigest||o.seriesSHA256!==f.j.baselineSeries||f.j.sourceFixedSHA!==sha(fixed.b)||ro.sha256!==n.seriesSHA256||oldRO.sha256!==o.seriesSHA256||ro.all.n!==64||oldRO.all.n!==64||f.j.years!==3)throw Error('baseline pairing/provenance mismatch');
const angle=(a,b)=>Math.abs((a-b+540)%360-180),sum=a=>a.reduce((s,v)=>s+v,0);
function gates(v){const c=v.cPeak,p=v.pressure;return {pressure:p.corr>=.85&&angle(p.modelMinimum,p.measuredMinimum)<=15&&Math.abs(p.modelRelativeRange-p.obsRelativeRange)<=.06,south:Math.abs(c[1].peakE15-6.6)<=.6&&angle(c[1].ls,160)<=15,north:Math.abs(c[0].peakE15-3.5)<=.875&&angle(c[0].ls,340)<=20,mola:c.every(x=>x.portionEquatorward>.5),annualOLR:Math.abs(v.OLRglobal-111.7)<=2.4,regionalOLR:v.OLRhold<=10,previousRO:v.roRMSE<=20,closure:v.energy.maxClosure<.1&&v.energy.maxMass<1e-8};}
const og=gates(o),ng=gates(n);
if(JSON.stringify(og)!==JSON.stringify(o.gates)||JSON.stringify(ng)!==JSON.stringify(n.gates))throw Error('gate mismatch');
const energyError=Math.max(Math.abs(n.solar.incoming-n.solar.reflected-n.solar.absorbed),Math.abs(n.solar.absorbed-sum(n.solarPartition.global)),Math.abs(n.drift.pressureMbar+n.drift.capMbar));
const delta={annualOLR:n.OLRglobal-o.OLRglobal,regionalOLR:n.OLRhold-o.OLRhold,pressureRange:n.pressure.modelRelativeRange-o.pressure.modelRelativeRange,northCap:n.cPeak[0].peakE15-o.cPeak[0].peakE15,southCap:n.cPeak[1].peakE15-o.cPeak[1].peakE15,RO64:{lower:ro.all.lower.RMSE_K-oldRO.all.lower.RMSE_K,upper:ro.all.upper.RMSE_K-oldRO.all.upper.RMSE_K,column:ro.all.column.RMSE_K-oldRO.all.column.RMSE_K}};
const out={fixtureSHA256:sha(f.b),openingSHA:f.j.openingSHA,priorSeriesSHA:o.seriesSHA256,candidateSeriesSHA:n.seriesSHA256,oldGates:og,newGates:ng,delta,energyAggregateResidual:energyError,climateGo:Object.values(ng).every(Boolean)&&ro.gate.allRMSEwithin20&&ro.gate.degradeVsQ11NoMoreThan5,pass:energyError<1e-8};
if(process.argv.includes('--series')){
 const series=process.env.Q15_CSV??find(['../carbon/verticalSW.csv','../mars-q15-carbon/verticalSW.csv'].map(p=>path.join(here,p)));
 if(!series||sha(fs.readFileSync(series))!==n.seriesSHA256)throw Error('Missing exact Q15 CSV; regenerate carbon/climate.mjs');
 const {scorePaths}=await import(pathToFileURL(path.join(project,'docs/research/Q-12/audit/score.mjs')).href);
 const scores=scorePaths({verticalSW:series,Q11:path.join(project,'docs/research/Q-11/carbon/modern-joint.csv.gz')});
 const v=scores.models.verticalSW;
 if(JSON.stringify(v.all)!==JSON.stringify(ro.all)||JSON.stringify(v.gate)!==JSON.stringify(ro.gate))throw Error('independent heldout score differs');
 out.seriesRecheck={n:scores.observations.n,sha256:v.provenance.sha256,all:v.all,gate:v.gate,pass:true};
}
console.log(JSON.stringify(out,null,2));
