// Q15 reproducible cross-year holdout and fixed-total-tau heating redistribution.
import fs from 'node:fs';import path from 'node:path';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {fileURLToPath,pathToFileURL} from 'node:url';
import {data,dataSHA,sampleSensitivity,pressureBins} from './weights.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),root=process.env.MARS_ROOT??[path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q14')].find(x=>fs.existsSync(path.join(x,'docs/research/Q-13/solar/solar.mjs')));
const hash=b=>crypto.createHash('sha256').update(b).digest('hex'),solarPath=path.join(root,'docs/research/Q-13/solar/solar.mjs'),solarSHA=hash(fs.readFileSync(solarPath));assert.equal(solarSHA,'6da643d961f5783775808f15bc54667fbca55f9cb4b23e707bf4108ce8b5c641');
const {directionalSW}=await import(pathToFileURL(solarPath).href);
const mean=x=>x.reduce((a,b)=>a+b,0)/x.length,sum=x=>x.reduce((a,b)=>a+b,0);
function cross(kind){
 const key=x=>[x.season,x.latMin,x.localClockNode].join(':'),a=data.weightsBySeasonLatNode.filter(x=>x.my===32&&x[kind+'Usable']),b=data.weightsBySeasonLatNode.filter(x=>x.my===33&&x[kind+'Usable']);
 const pairs=b.map(x=>[a.find(y=>key(y)===key(x)),x]).filter(([x])=>x).map(([x,y])=>({key:key(x),reference:x[kind].lowerFraction,holdout:y[kind].lowerFraction,nReference:x[kind].n,nHoldout:y[kind].n,missingReference:x[kind].missingPerCell.median,missingHoldout:y[kind].missingPerCell.median}));
 const err=pairs.map(p=>p.reference-p.holdout),ctl=pairs.map(p=>.5-p.holdout);
 return {nReferenceGroups:a.length,nHoldoutGroups:b.length,nPaired:pairs.length,baselineUniformRMSE:Math.sqrt(mean(ctl.map(x=>x*x))),referenceToHoldoutRMSE:Math.sqrt(mean(err.map(x=>x*x))),referenceToHoldoutMAE:mean(err.map(Math.abs)),pairs};
}
const shapes={uniform:[.5,.5]};
for(const my of [32,33])for(const kind of ['strict','conditional']){
 const z=sampleSensitivity({my,kind});shapes[`${my}-${kind}`]=z.weights;shapes[`${my}-${kind}-extension0`]=z.weightsExt0;shapes[`${my}-${kind}-extension2`]=z.weightsExt2;
}
const control=[];
for(const tau of [.2,.5,1.1])for(const mu of [.3,.7])for(const [shape,w] of Object.entries(shapes)){
 const S=200,albedo=.25,layers=w.map(f=>({tauVis:tau*f,omega:.93,g:.65}));
 assert(Math.abs(sum(layers.map(l=>l.tauVis))-tau)<1e-12);const r=directionalSW({S,mu,albedo,layers,nSource:24});assert(Math.abs(S-r.surfaceAbsorbed-r.reflected-sum(r.layerAbsorbed))<1e-8);
 control.push({tau,mu,S,albedo,shape,weights:w,...r,lowerFractionOfAtmosphericSW:r.layerAbsorbed[0]/sum(r.layerAbsorbed),heatingRateKPerSolNoCooling:r.layerAbsorbed.map(q=>q*88775/((610/3.71/2)*730))});
}
const d0=control.find(x=>x.tau===.5&&x.mu===.7&&x.shape==='uniform'),compare=control.filter(x=>x.tau===d0.tau&&x.mu===d0.mu).map(x=>({shape:x.shape,weights:x.weights,lowerAbs:x.layerAbsorbed[0],upperAbs:x.layerAbsorbed[1],deltaLower:x.layerAbsorbed[0]-d0.layerAbsorbed[0],deltaUpper:x.layerAbsorbed[1]-d0.layerAbsorbed[1],deltaSurface:x.surfaceAbsorbed-d0.surfaceAbsorbed,deltaReflected:x.reflected-d0.reflected}));
const pairsConditional=cross('conditional'),pairsStrict=cross('strict');
console.log(JSON.stringify({dataSHA,solarSHA,method:'MY32 sample shapes predict independent same-season 30° latitude/local-clock groups MY33, no filling missing dates/groups; pressure-profile fractions may depend on PDS extrapolation. SW frozen operator total tau and optics exactly conserved; no new heating source and no climate run.',pairsConditional,pairsStrict,shapes,representative:{S:200,mu:.7,tau:.5,albedo:.25,compare},control},null,2));
