import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
import {project} from './solver.mjs';import {warmState,modern} from './driver.mjs';import {makePrepare,sourceSHA} from './adapter.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),q13=path.join(project,'docs/research/Q-13'),q12=path.join(project,'docs/research/Q-12');
const {observedOptics}=await import(pathToFileURL(path.join(q12,'carbon/observed-optics.mjs')).href),{scorePaths}=await import(pathToFileURL(path.join(q12,'audit/score.mjs')).href);
const get=f=>JSON.parse(f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f)),find=(...p)=>p.find(x=>fs.existsSync(x)),sha=f=>createHash('sha256').update(f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f)).digest('hex');
const baseline=get(path.join(q13,'carbon/paired.json.gz')),fixed=get(find(path.join(here,'same-state.json'),path.join(here,'same-state.json.gz')));
if(fixed.sourceVerticalSHA!==sourceSHA)throw Error('Vertical SW source changed after fixed-state test');
const common={legacySW:null,directional:true,spectral:true,opticalLag:true,angularSurface:true};
const warm=warmState({...common,spectral:false,optics:observedOptics().fn},4);
if(warm.sha256!==baseline.rows.spectral.openingDigest)throw Error('Opening not exact Q13');
// Clear cache because the stored Q13 old directional responses must not crowd
// out new compact adding responses. Physical state and digest unchanged.
const opening={...warm,solarCache:new Map()};
const cfg={...common,optics:observedOptics().fn,opticsTag:'Exact Q12 MY26 observed + explicit .5 fallback',solarOperatorTag:'Q15 compact 8-table 6.5e-1 HG minimum mu=.01 old fallback',prepareSolar:makePrepare()};
const file=path.join(here,'verticalSW.csv'),candidate=modern(cfg,file,{opening,years:3});candidate.seriesSHA256=sha(file);
const scores=scorePaths({verticalSW:file,Q11:path.join(project,'docs/research/Q-11/carbon/modern-joint.csv.gz')});
const r=scores.models.verticalSW;
console.log(JSON.stringify({parentCommit:'7f9a7f1b7794d3690436bc1efb4332540f11a46f',openingSHA:opening.sha256,openingYears:4,years:3,baselineSeries:baseline.rows.spectral.seriesSHA256,sourceVerticalSHA:sourceSHA,sourceFixedSHA:sha(find(path.join(here,'same-state.json'),path.join(here,'same-state.json.gz'))),solver:'same Q13 50/50 dust profile, same source total tau and A; change only verified vertical directional transfer plus tiny old μ<.01 fallback',rows:{verticalSW:candidate},RO:{n:scores.observations.n,baseline:baseline.RO.models.spectral,verticalSW:{all:r.all,gate:r.gate,sha256:r.provenance.sha256}},status:'Conditional paired modern test; no canonical approval. Numerical transport gate is not proof of actual modern vertical heating or thick climate.'},null,2));
