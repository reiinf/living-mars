// Independent annual/season/latitude aggregate arithmetic from pinned paired
// fixed-state output. No re-fitting and no new full climate run.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
const here=path.dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(fs.existsSync),sha=b=>createHash('sha256').update(b).digest('hex');
const f=find(['../carbon/same-state.json.gz','../carbon/same-state.json','../mars-q15-carbon/same-state.json','../mars-q15-carbon/same-state.json.gz'].map(p=>path.join(here,p)));
const raw=f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f),r=JSON.parse(raw);
const e=find(['../energy/vertical.mjs','../mars-q15-energy/vertical.mjs'].map(p=>path.join(here,p)));
if(sha(fs.readFileSync(e))!==r.sourceVerticalSHA)throw Error('candidate hash mismatch');
if(r.sourceSHA!=='e510fb0ce803fb3ab4eebd3ff3b2bf8088f8539153a92fb51815d4fcb318e63b')throw Error('Q13 source mismatch');
const fields=['incoming','reflected','ASR','surface','lower','upper','atmosphere'],sum=a=>a.reduce((s,v)=>s+v,0),diff=(x,y)=>Object.fromEntries(fields.map(k=>[k,y[k]-x[k]])),err=(a,b)=>Math.max(...fields.map(k=>Math.abs(a[k]-b[k]))),w=lat=>(Math.sin((lat+2.5)*Math.PI/180)-Math.sin((lat-2.5)*Math.PI/180))/2;
const mean=(rows,wt)=>Object.fromEntries(fields.map(k=>[k,sum(rows.map(x=>x[k]*wt(x)))/sum(rows.map(wt))]));
const res={};for(const [k,v]of Object.entries(r.results)){
 const all=[v,...v.seasons,...v.latitude,...v.seasonLat.flat()];
 const closure=Math.max(...all.map(x=>Math.max(Math.abs(x.incoming-x.reflected-x.surface-x.lower-x.upper),Math.abs(x.ASR-(x.incoming-x.reflected)),Math.abs(x.atmosphere-x.lower-x.upper))));
 const annS=mean(v.seasons,x=>x.days),annL=mean(v.latitude,x=>w(x.lat)),bySeason=v.seasonLat.map(a=>mean(a,x=>w(x.lat)));
 const byL=v.latitude.map((x,i)=>mean(v.seasonLat.map(z=>z[i]),x=>x.days));
 res[k]={closure,areaWeight:sum(v.latitude.map(x=>w(x.lat))),fromSeason:annS,fromLatitude:annL,maxAggregateError:Math.max(err(v,annS),err(v,annL),...v.seasons.map((x,i)=>err(x,bySeason[i])),...v.latitude.map((x,i)=>err(x,byL[i]))),minFlux:Math.min(...all.flatMap(x=>fields.map(k=>x[k])))};
}
const {old,new:nu}=r.results,oldDiff=Math.max(...Object.keys(r.fullOldReference).map(k=>Math.abs(old[k]-r.fullOldReference[k]))),annual=diff(old,nu),cells=old.seasonLat.flatMap((rows,s)=>rows.map((x,i)=>({seasonLs:[s*90,(s+1)*90],lat:x.lat,...diff(x,nu.seasonLat[s][i])})));
const maxima=Object.fromEntries(fields.map(k=>[k,cells.reduce((a,b)=>Math.abs(a[k])>Math.abs(b[k])?a:b)]));
const pass=r.stride===1&&r.samples.length===686&&oldDiff<1e-8&&Object.values(res).every(x=>x.closure<1e-8&&x.maxAggregateError<1e-8&&x.minFlux>=0)&&Math.abs(annual.incoming)<1e-8;
console.log(JSON.stringify({sourceSHA256:sha(raw),sourceVerticalSHA:r.sourceVerticalSHA,rows:r.samples.length,oldFullReferenceMaxErrorWm2:oldDiff,checks:res,annual,largestSeasonLatChanges:maxima,pass},null,2));
