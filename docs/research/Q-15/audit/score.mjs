import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
import {cases,caseBytes} from './reference.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),hash=b=>createHash('sha256').update(b).digest('hex');
const find=(...p)=>p.find(x=>fs.existsSync(x));
const f=process.env.Q15_VERTICAL??find(path.join(here,'../energy/vertical.mjs'),path.join(here,'../mars-q15-energy/vertical.mjs'));
if(!f)throw Error('Missing independently evaluated energy/vertical.mjs');
const sourceHash=hash(fs.readFileSync(f)),{verticalSW}=await import(pathToFileURL(path.resolve(f)).href);
const r=JSON.parse(fs.readFileSync(path.join(here,'reference-results.json')));
if(r.caseSHA256!==hash(caseBytes))throw Error('frozen case mismatch');
const controls=[{id:'8-table',nStreams:8,beamMode:'table'},{id:'8-exact',nStreams:8,beamMode:'exact'},{id:'16-table',nStreams:16,beamMode:'table'},{id:'16-exact',nStreams:16,beamMode:'exact'},{id:'32-exact',nStreams:32,beamMode:'exact'}];
const summaries={};const sum=x=>x.reduce((s,v)=>s+v,0);
for(const cfg of controls){
 const rows=cases.map(c=>{
  const obs=r.rows.find(x=>x.id===c.id),target=c.extreme?.01:.005;
  try{
   const x=verticalSW({...c,...cfg,S:1});
   const values=[x.surfaceAbsorbed,...x.layerAbsorbed,x.reflected];
   if(values.length!==obs.fractions.length||values.some(v=>!Number.isFinite(v)))throw Error('invalid fluxes');
   const delta=values.map((v,i)=>v-obs.fractions[i]),rawMax=Math.max(...delta.map(Math.abs)),rawRMSE=Math.sqrt(sum(delta.map(d=>d*d))/delta.length),extr=Math.max(...delta.map((d,i)=>Math.max(0,Math.abs(d)-(c.method==='exact'?0:3*obs.stderr[i]))));
   const residual=1-sum(values);
   return {id:c.id,extreme:c.extreme,target,values,delta,rawMax,rawRMSE,excessAbove3Sigma:extr,residual,candidateResidual:x.residual,positive:values.every(v=>v>=-1e-10),closure:Math.abs(residual)<=1e-10&&Math.abs(x.residual)<=1e-10,rawPass:rawMax<=target,pass:extr<=target,uncertainty:obs.stderr};
  }catch(e){return {id:c.id,extreme:c.extreme,target,failedClosed:String(e?.message??e)};}
 });
 const reg=rows.filter(x=>!x.extreme&&x.values),extra=rows.filter(x=>x.extreme&&x.values);
 const metrics=a=>({n:a.length,maxAbs:Math.max(...a.map(x=>x.rawMax)),rmse:Math.sqrt(sum(a.flatMap(x=>x.delta.map(d=>d*d)))/sum(a.map(x=>x.delta.length))),maxResidual:Math.max(...a.map(x=>Math.abs(x.residual))),allPositive:a.every(x=>x.positive),allClosure:a.every(x=>x.closure),rawPassCount:a.filter(x=>x.rawPass).length,passCount:a.filter(x=>x.pass).length});
 summaries[cfg.id]={config:cfg,regular:metrics(reg),extreme:metrics(extra),failedClosed:rows.filter(x=>x.failedClosed).map(x=>[x.id,x.failedClosed]),rows};
}
console.log(JSON.stringify({referenceSHA256:hash(fs.readFileSync(path.join(here,'reference-results.json'))),candidateSHA256:sourceHash,caseSHA256:r.caseSHA256,summaries},null,2));
