// Re-run from any directory. Raw scientific downloads are optional, not part of the compact package.
import fs from 'node:fs';import path from 'node:path';import {gunzipSync} from 'node:zlib';import {fileURLToPath} from 'node:url';
import {sha} from './reference.mjs';import {analyzeCases} from './audit.mjs';import {shadowLedger} from './ledger.mjs';import {opticalAudit} from './spatial.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),find=(...pp)=>pp.filter(Boolean).find(p=>fs.existsSync(p)),base=process.env.Q17_MODEL??find(path.join(here,'../model'),path.join(here,'../mars-q17-model'));
if(!base)throw Error('Missing published Q17 model directory');const buf=gunzipSync(fs.readFileSync(path.join(base,'sector-daily.json.gz'))),boundary=gunzipSync(fs.readFileSync(path.join(base,'forcing.json.gz'))),data=JSON.parse(buf),f=JSON.parse(boundary),m=JSON.parse(fs.readFileSync(path.join(base,'results.json')));
if(sha(buf)!==m.seriesRawSHA||sha(boundary)!==m.forcingSHA)throw Error('Model fixture hash mismatch');
const budget=shadowLedger(data,f);if(!Object.values(budget).every(x=>x.passedRoundedOutputConsistency))throw Error('Independently reconstructed mass failed');
const d=analyzeCases(data);for(const [k,v] of Object.entries(d.metrics))if(k!=='Q15'&&Math.abs(v.distribution.peakOfAreaMeanKgM2-m.cases[k].peak.kgM2)>1e-7)throw Error('Independent hourly endpoints cannot reproduce main area mean peak '+k);
const observation=process.argv[2]??find(path.join(here,'../observations/crism.json'),path.join(here,'../mars-q17-observations/crism.json'));const out={fullCasesInputRawSHA:sha(buf),boundaryRawSHA:sha(boundary),planetTime:'days of research replay, not archive ages',conservation:budget,verification:d};
if(observation){const b=fs.readFileSync(observation);out.opticalObservedSHA=sha(b);out.optical={primaryAtLeast30of150OneDegreeCells:opticalAudit(data,JSON.parse(b),{minimumSubcells:30}),allValidAsSensitivity:opticalAudit(data,JSON.parse(b))};}
const native=process.argv[3]??(observation?path.join(path.dirname(observation),'crism-full-native.json'):null);
if(native&&fs.existsSync(native)){const b=fs.readFileSync(native),j=JSON.parse(b);if(j.nativePPD!==64||j.rows.length!==96||JSON.stringify(j.seasons)!=='[20,80,140,200]')throw Error('wrong native seasonal subset');out.opticalNativeFourSeasons={sourceSHA:sha(b),fixedSeasons:j.seasons,availableCells:j.rows.length,summary:opticalAudit(data,j,{minimumSubcells:30})};}
console.log(JSON.stringify(out,null,2));
