import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {verticalSW,prepareColumn} from './vertical.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),find=(...p)=>p.filter(Boolean).find(x=>fs.existsSync(x)),hash=f=>createHash('sha256').update(fs.readFileSync(f)).digest('hex');
const solar=find(process.env.Q13_SOLAR,path.join(here,'../../Q-13/solar/solar.mjs'),path.join(here,'../mars-live-q14/docs/research/Q-13/solar/solar.mjs'));
const audit=find(process.env.Q15_AUDIT,path.join(here,'../audit'),path.join(here,'../mars-q15-audit'));
if(!solar||!audit)throw Error('Provide Q13_SOLAR (solar.mjs) and Q15_AUDIT (directory path)');
const {directionalSW}=await import(pathToFileURL(solar)),casePath=path.join(audit,'cases.json'),refPath=path.join(audit,'reference-results.json');
const {cases}=JSON.parse(fs.readFileSync(casePath)),ref=JSON.parse(fs.readFileSync(refPath));if(ref.caseSHA256!==hash(casePath))throw Error('independent heldout hash differs');
const sum=a=>a.reduce((s,x)=>s+x,0),vec=x=>[x.surfaceAbsorbed,...x.layerAbsorbed,x.reflected],maxAbs=a=>Math.max(...a.map(Math.abs)),delta=(a,b)=>a.map((v,i)=>v-b[i]),rmse=a=>Math.sqrt(sum(a.map(x=>x*x))/a.length);
const rows=cases.map(c=>{const target=ref.rows.find(r=>r.id===c.id),b=vec(directionalSW({...c,S:1})),e0=delta(b,target.fractions);
 const base={id:c.id,extreme:c.extreme,mu:c.mu,tau:sum(c.layers.map(x=>x.tauVis)),truth:target.fractions,referenceStd:target.stderr,Q13:b,Q13error:e0};
 try{const x=verticalSW({...c,S:1}),v=vec(x),e=delta(v,target.fractions),refine=vec(verticalSW({...c,S:1,nStreams:16,beamMode:'exact',seedRatio:.001})),angular=vec(verticalSW({...c,S:1,nStreams:16,beamMode:'exact'})),thin=vec(verticalSW({...c,S:1,seedRatio:.001})),exact=vec(verticalSW({...c,S:1,beamMode:'exact'}));
 return {...base,Q15:v,Q15error:e,convergence:{angular16:maxAbs(delta(angular,exact)),thin4x:maxAbs(delta(thin,v)),phaseTable:maxAbs(delta(exact,v)),combined:maxAbs(delta(refine,v))},residual:x.residual};
 }catch(e){return {...base,unsupported:String(e.message)};}
});
const included=rows.filter(x=>x.Q15&&!x.extreme),extreme=rows.filter(x=>x.extreme&&x.Q15);
function metrics(a,key){const all=a.flatMap(x=>x[key]);return {n:a.length,maxAbs:maxAbs(all),rmse:rmse(all)};}
const lower=rows.find(x=>x.id.includes('lower_concentrated')),upper=rows.find(x=>x.id.includes('upper_concentrated'));
const result={source:{code:hash(path.join(here,'vertical.mjs')),q13:hash(solar),cases:hash(casePath),independentReference:hash(refPath)},predeclaredGate:{primary:'normalized per-channel max error ≤.005 for regular heldout, ≤.01 for declared supported extreme; nonnegative, closure ≤1e−10. Amortized initialization <.1ms/ray on 1000 distinct daily columns; unsupported >.85 HG explicit. Independent heldout not parameter tuning.',scope:'photon transport under given optical/geometry assumptions, not measured thermal forcing or canonical integration'},rows,regular:{Q13:metrics(included,'Q13error'),Q15:metrics(included,'Q15error'),maxConvergence:Object.fromEntries(['angular16','thin4x','phaseTable','combined'].map(k=>[k,Math.max(...included.map(x=>x.convergence[k]))]))},edge:{Q13:metrics(extreme,'Q13error'),Q15:metrics(extreme,'Q15error')},unsupported:rows.filter(x=>x.unsupported).map(x=>[x.id,x.unsupported])};
console.log(JSON.stringify(result,null,2));
