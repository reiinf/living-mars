
import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import path from 'node:path';import {project,Q11,init3,step3,replaceAir3,state3} from './vertical.mjs';import {roPrior} from './run.mjs';
const {G,L,CP,TR,DAY,caps,sumQ}=Q11,mola=fs.readFileSync(path.join(project,'assets/mola-height.bin')),q={co2:6.5,n2:.15,ar:.15,o2:.01,co:.01,other:.01};
const read=f=>JSON.parse(fs.readFileSync(new URL('./'+f,import.meta.url)));
test('pressure, temperature and local time indices are certified, no solar angle confusion',()=>{
 assert.deepEqual(roPrior.map(r=>r.ls),[185.26,185.49]);assert.deepEqual(roPrior.map(r=>r.LT),[13.951,13.287]);assert.ok(roPrior.every(r=>r.columnT>173&&r.columnT<176));const a=read('modern-results.json');assert.ok(a.erratum.oldPairRMSEK>4&&a.erratum.oldPairRMSEK<4.2);
});
test('independent stored energy closure under pressure change, ground & both gas levels & latent CO2',()=>{
 const s=init3(mola,q,{legacySW:null,dust:{vis:.2,ir:.128,ssa:.93,g:.65,weights:[.5,.5]}});
 const energy=()=>s.bands.reduce((a,g,i)=>{const c=s.cols[i],at=s.layer[i];return a+g.w*(c.C.reduce((z,v,j)=>z+v*(c.T[j]-TR),0)+CP*c.m*(c.T[0]-TR)-L*c.m+sumQ(s.q)*100/G*CP*g.pFactor*((at[0]+at[1])/2-TR));},0);
 const total=()=>sumQ(s.q)+caps(s).reduce((a,b)=>a+b,0);const H=Array(s.N).fill(0);H[1]=-.2;H[30]=.3;
 // Force an unstable initial gas lapse to test the convective branch, rather than counting a zero flux as a test.
 s.layer[18].set([245,120]);let conv=0;
 for(let d=0;d<120;d++){if(d===10){const old=energy(),f=replaceAir3(s,{...s.q,co2:s.q.co2+.8});assert.ok(Math.abs(energy()-old-f)<1e-6);}
  const priorE=energy(),priorM=total();step3(s,{heatW:d===11?2:0,latentH2OW_m2:H});
  const f=s.lastFlux,E=(f.absorbed+f.heat+f.latentH2O-f.olr)*DAY;assert.ok(Math.abs(energy()-priorE-E)<.002);assert.ok(Math.abs(total()-priorM)<1e-8);assert.ok(Math.abs(f.diff)<1e-12);conv+=f.conv;assert.ok(s.cols.every(c=>c.m>=0));}
 const thick=init3(mola,{co2:190,n2:5,ar:2,o2:.5,co:.3,other:.2},{dt:.25,phase:false});thick.layer[18].set([310,100]);step3(thick);assert.ok(thick.lastFlux.conv>0&&thick.maxClosure<.1);assert.ok(s.maxClosure<.1&&s.maxPressureMatch<1e-8&&s.maxSensFlux<1e-8);assert.deepEqual(state3(s).pressureCenters,[.75,.25]);
});
test('no separate supply from polar frost in VIII and no-impact control',()=>{
 const w=read('world.json');assert.ok(w.dry.maxSourceClosureMbar<1e-10);assert.ok(w.vertical.lastYear.swing>.2);
 assert.equal(w.noImpact.sourceIntegratedMbar,0);assert.equal(w.noImpact.heatInjectedJm2,0);
 assert.ok(Math.abs(w.vertical.deepEnd-w.dry.deepEnd)<1e-10);assert.ok(Math.abs(w.lowDust.deepEnd-w.dry.deepEnd)<1e-10);assert.ok(Math.abs(w.highDust.deepEnd-w.dry.deepEnd)<1e-10);
 for(const v of Object.values(w)){assert.ok(v.maxSpeciesResidualMbar<1e-8&&v.maxEnergyJm2<.1);}
 assert.ok(Math.abs(w.coarseShort.lastYear.swing-w.refined.lastYear.swing)<.05);
});
test('passing individual observations is not climate promotion; actual dust fails full gate',()=>{
 const r=read('modern-results.json'),a=r.rows;assert.ok(a.dustLow.gates.pressure&&a.dustLow.gates.south&&a.dustLow.gates.north);
 assert.equal(a.dustLow.gates.regionalOLR,false);assert.equal(a.verticalOnly.gates.south,false);assert.ok(a.verticalOnly.gates.previousRO);
 assert.ok(Object.values(a).every(v=>v.gates.closure&&!Object.values(v.gates).every(Boolean)));const o=r.observed;
 assert.ok(o.source.forcedAreaTime>.8&&o.source.forcedAreaTime<1);assert.equal(o.result.gates.pressure,false);assert.equal(o.result.gates.annualOLR,false);
});

