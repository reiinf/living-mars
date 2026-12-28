
import fs from 'node:fs'; import path from 'node:path'; import {fileURLToPath,pathToFileURL} from 'node:url'; import {gunzipSync} from 'node:zlib';
import {project,Q11} from './vertical.mjs';import {roPrior} from './run.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),read=f=>JSON.parse(fs.readFileSync(path.join(here,f))),mean=a=>a.reduce((s,v)=>s+v,0)/a.length,rmse=(a,b)=>Math.sqrt(mean(a.map((x,i)=>(x-b[i])**2))),ad=(a,b)=>Math.abs((a-b+540)%360-180);
const bands=Q11.mesh(fs.readFileSync(path.join(project,'assets/mola-height.bin')),36);
const rp=[path.resolve(here,'../energy/mcs-profiles.json'),path.resolve(here,'../mars-q12-energy/mcs-profiles.json')].find(x=>fs.existsSync(x)),mcs=JSON.parse(fs.readFileSync(rp,'utf8'));
export function rescore(v,csv){
 const rows=csv.trim().split(/\r?\n/).slice(1).map(z=>z.split(',').map(Number)),near=l=>rows.reduce((z,n)=>ad(z[1],l)<ad(n[1],l)?z:n),latI=l=>Math.max(0,Math.min(35,Math.floor((l+90)/5)));
 v.ro=roPrior.map(a=>{let r=near(a.ls),T=r.slice(4+4*latI(a.lat),6+4*latI(a.lat)),col=mean(T);return{...a,model:T,columnModel:col,deltaK:col-a.columnT};});
 v.roRMSE=rmse(v.ro.map(q=>q.columnModel),v.ro.map(q=>q.columnT));v.gates.previousRO=v.roRMSE<=20;
 const mcsRows=mcs.map(obs=>{let r=near(obs.ls),i=latI(obs.lat),pLocal=r[2]*100*bands[i].pFactor;if(obs.pPa>pLocal)return null;return {...obs,localPsPa:pLocal,model:r[4+4*i+(obs.pPa>pLocal*.5?0:1)]};}).filter(Boolean),mcsHold=mcsRows.filter(r=>r.ls>=180);
 v.mcsScore={total:mcs.length,eligible:mcsRows.length,heldout:mcsHold.length,rmse:rmse(mcsRows.map(r=>r.model),mcsRows.map(r=>r.mean2LT)),heldoutRMSE:rmse(mcsHold.map(r=>r.model),mcsHold.map(r=>r.mean2LT)),rows:mcsRows,note:'MCS day/night average and point pressure vs model layer mass-mean; pressure mapped with local Ps; diagnostic'};
 return v;
}
const old=JSON.parse(fs.readFileSync(path.join(project,'docs/research/Q-11/carbon/modern.json'))),q11rows=gunzipSync(fs.readFileSync(path.join(project,'docs/research/Q-11/carbon/modern-joint.csv.gz'))).toString().trim().split(/\r?\n/).slice(1).map(z=>z.split(',').map(Number));
const baseline=roPrior.map(a=>({...a,modelCol:q11rows.reduce((z,n)=>ad(z[1],a.ls)<ad(n[1],a.ls)?z:n)[3+3*Math.floor((a.lat+90)/5)]}));
const baselineRO=rmse(baseline.map(r=>r.modelCol),baseline.map(r=>r.columnT));
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 // Correct coordinates in saved physics outputs from six-decimal CSV, without rerunning physics.
 // Every underlying pressure/cap/flux result remains unchanged; tiny rounding is explicit.
 const obs=read('modern-observed.json'),rows=fs.existsSync(path.join(here,'modern-run.json'))?read('modern-run.json'):{verticalOnly:read('modern-core.json').verticalOnly,...read('modern-dust.json'),...read('modern-extra.json')};
 for(const [k,v] of Object.entries(rows))rescore(v,fs.readFileSync(path.join(here,k+'.csv'),'utf8'));
 rescore(obs.result,fs.readFileSync(path.join(here,'observedOptics.csv'),'utf8'));
 console.log(JSON.stringify({erratum:{wrongHeader:['22=Sun-Earth-spacecraft angle','23=DSN elevation'],correctHeader:['13=solar longitude','20=local true solar time'],oldPair:baseline,oldPairRMSEK:baselineRO,oldPublishedRO:old.sameD.ro,note:'Old whole-column 40K discrepancy was a coordinate error. Correct all Q12 RO statistics from 6-digit stored temperatures; no physics rerun needed.'},rows,observed:obs},null,2));
}

