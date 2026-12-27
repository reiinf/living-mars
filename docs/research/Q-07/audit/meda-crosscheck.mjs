/** Independent application of the actual Q07 candidate column to the fixed, dry Jezero experiment.
 * Decision fixed before reading held-out ground temperatures: same 26 widths, same gamma grid, spin and forcing
 * as the dedicated MEDA dry solver. Only train 30/31 selects gamma, 32/33 forcing only, 34/35 final.
 * Standalone diagnostics: not a ground truth, a Mars map change, or a calibration of Hellas water.
 */
import fs from 'node:fs'; import path from 'node:path'; import {fileURLToPath,pathToFileURL} from 'node:url';import assert from 'node:assert/strict';import {holdoutCheck} from './physics.mjs';
const here=path.dirname(fileURLToPath(import.meta.url));
const mod=[process.env.MARS_COLUMN_MODULE,path.resolve(here,'../mars-daily-multilayer/column.mjs'),path.resolve(here,'../multilayer/column.mjs')].find(x=>x&&fs.existsSync(x));
const meda=[process.env.MARS_MEDA_ROOT,path.resolve(here,'../mars-daily-meda'),path.resolve(here,'../meda')].find(x=>x&&fs.existsSync(path.resolve(x,'run.mjs')));
if(!mod||!meda)throw Error('Require MARS_COLUMN_MODULE and MARS_MEDA_ROOT');
const {grid,initial,step,ledger,workspace,surfaceK,energy,check}=await import(pathToFileURL(mod).href);
const {SOL,periodic,boundary,score,curves}=await import(pathToFileURL(path.resolve(meda,'run.mjs')).href);
const gridGamma=Array.from({length:11},(_,i)=>150+50*i),mean=a=>a.reduce((i,x)=>i+x,0)/a.length;
const disallow=new Set(['groundK','target','temperatureTargetK','metrics','observed','upwellingLW']);
const validData=d=>{assert.deepEqual(d.train,[30,31]);assert.deepEqual(d.holdout,[34,35]);for(const day of [30,31,32,33,34,35])assert(d.sols[day]);};
export function actualCurves(d,gamma,{steps=480,spin=70,withLedger=true,stop=35}={}){
 validData(d);const dt=SOL/steps,cv=1.2e6,alpha=(gamma/cv)**2,delta=gamma/cv*Math.sqrt(SOL/Math.PI),top=.095*delta;
 const widths=Array.from({length:26},(_,i)=>top*1.1**i),D=widths.reduce((x,a)=>x+a,0),site={C:cv*D,water:0,salt:0,dryMoles:40};
 const g=grid(site,{alpha,gamma,topDz:top,maxDz:2*D,growth:1.1,albedo:.147,emissivity:1});
 assert.equal(g.n,26);assert(Math.max(...widths.map((w,i)=>Math.abs(w-g.dx[i])))<1e-12);
 const forcing={};for(let id=30;id<=stop;id++){
   // No access to observed ground temperature/upward radiation, even on training days. Train targets score AFTER.
   const protectedData=new Proxy(d.sols[id],{get(obj,k){if(disallow.has(k))throw Error('target leaked into forcing: '+k);return obj[k];}});
   const fn=boundary(protectedData);forcing[id]=Array.from({length:steps},(_,i)=>fn((i+.5)*24/steps));
 }
 const Ti=(mean(forcing[30].map(f=>.853*f.sw+f.lw))/5.670374419e-8)**.25,s=initial(g,Ti),w=workspace(g),b=ledger(g),H0=energy(s),ret={};
 function integrate(day,record){const vals=[];for(let i=0;i<steps;i++){
   const f=forcing[day][i];step(g,s,f,dt,b,w);
   if(record)vals.push([(i+1)*24/steps,surfaceK(g,s,f)]);
 }check(s,g);return vals;}
 for(let n=0;n<spin;n++)integrate(30,false);for(let n=30;n<=stop;n++)ret[n]=integrate(n,true);
 const H1=energy(s),Q=b.swAbsJ+b.lwAbsDownJ-b.lwUpJ+b.sensibleJ+b.bottomJ;assert.equal(b.imposedTestJ,0);assert(Math.abs(H1-H0-Q)<.02);
 return {temps:ret,ledger:withLedger?{netBoundaryJ:Q,heatResidualJ:H1-H0-Q,TinitialK:Ti,depthM:D,n:g.n}:null};
}
export function crossCheck(data){validData(data);
 const train=gridGamma.map(gamma=>{const r=actualCurves(data,gamma,{stop:31,withLedger:false}); const scores=data.train.map(i=>score(data,i,t=>periodic(r.temps[i],t)).RMSE_K);return {gamma,scores,meanRMSE:mean(scores)};});
 const winner=train.reduce((a,b)=>a.meanRMSE<=b.meanRMSE?a:b).gamma;
 const c=actualCurves(data,winner),separate=curves(data,winner).temps;
 const held=data.holdout.map(id=>{
  const pairs=data.sols[id].groundK.filter(Boolean).map(x=>{const pred=periodic(c.temps[id],x[0]),other=periodic(separate[id],x[0]);return {t:x[0],obs:x[1],pred,other};});
  const err=pairs.map(p=>p.pred-p.obs),dr=pairs.map(p=>p.pred-p.other);
  const amplitude=xs=>Math.max(...xs)-Math.min(...xs);
  return {id,bins:pairs.length,rmseK:Math.sqrt(mean(err.map(x=>x*x))),biasK:mean(err),rangeErrorK:amplitude(pairs.map(p=>p.pred))-amplitude(pairs.map(p=>p.obs)),fractionHours:new Set(pairs.map(p=>Math.floor(p.t))).size/24,hasNight:pairs.some(p=>p.t<6),hasAfternoon:pairs.some(p=>p.t>=12&&p.t<18),
   rmsNumericalSolverDifferenceK:Math.sqrt(mean(dr.map(x=>x*x))),maxNumericalDifferenceK:Math.max(...dr.map(Math.abs))};
 });
 return {scope:'dry Jezero only; provisional PDS flags and empirical sky fallback; not a wet validation',trainIds:data.train,holdoutIds:data.holdout,selectedGamma:winner,train,held,
  checks:holdoutCheck({trainIds:data.train,holdoutIds:data.holdout,targetInForcing:false,targetUsedToChooseTrials:false,scope:'dry-Jezero',rows:held}),ledger:c.ledger};
}
export function loadVerifiedBins(file=path.resolve(meda,'bins.json')){const d=JSON.parse(fs.readFileSync(file,'utf8'));validData(d);return d;}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 const data=loadVerifiedBins(process.argv[2]);
 console.log(JSON.stringify(crossCheck(data),null,2));
}
