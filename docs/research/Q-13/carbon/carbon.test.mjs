
import test from 'node:test';import assert from'node:assert/strict';import fs from'node:fs';import path from'node:path';
import{init3,step3,replaceAir3,project,Q11,available}from'./solver.mjs';
const{G,L,CP,TR,DAY,sumQ,caps}=Q11,mola=fs.readFileSync(path.join(project,'assets/mola-height.bin')),q={co2:6.5,n2:.15,ar:.15,o2:.01,co:.01,other:.01};
const read=f=>readBlock(f);
test('unchanged fixed-mu Q12 reproduces published 687-day series hash and annual flux',()=>{
 const a=read('baseline.json'),r=a.rows.baseline;
 assert.equal(r.seriesSHA256,a.RO.models.Q12.sha256);
 assert.ok(Math.abs(r.OLRglobal-a.Q12Frozen.priorSolar.annualOLR)<1e-10);
 assert.ok(Math.abs(r.solar.absorbed+r.solar.reflected-r.solar.incoming)<1e-10);
 assert.ok(r.solar.bond>.28&&r.solar.bond<.282);
});
test('transparent air Lambert surface: new zenith quadrature equals old daily absorbed flux',()=>{
 const a=init3(mola,q,{legacySW:null,phase:false}),b=init3(mola,q,{legacySW:null,phase:false,directional:true});
 for(let d=0;d<12;d++){step3(a);step3(b);assert.ok(Math.abs(a.lastFlux.absorbed-b.lastFlux.absorbed)<1e-8);}
 assert.ok(Math.abs(a.lastFlux.olr-b.lastFlux.olr)<1e-8);assert.ok(b.maxClosure<.1);
});
test('directional energy/phase/variable atmosphere closure with independently recomputed stores',()=>{
 const s=init3(mola,q,{legacySW:null,directional:true,dust:{vis:.3,ir:.19,ssa:.93,g:.65,weights:[.5,.5]}});
 const energy=()=>s.bands.reduce((a,g,i)=>{const c=s.cols[i],at=s.layer[i];return a+g.w*(c.C.reduce((z,v,j)=>z+v*(c.T[j]-TR),0)+CP*c.m*(c.T[0]-TR)-L*c.m+sumQ(s.q)*100/G*CP*g.pFactor*((at[0]+at[1])/2-TR));},0);
 const total=()=>sumQ(s.q)+caps(s).reduce((a,b)=>a+b,0);const H=Array(s.N).fill(0);H[1]=-.2;H[30]=.3;
 for(let d=0;d<90;d++){if(d===10){const old=energy(),f=replaceAir3(s,{...s.q,co2:s.q.co2+.8});assert.ok(Math.abs(energy()-old-f)<1e-6);}
  const priorE=energy(),priorM=total();step3(s,{heatW:d===11?2:0,latentH2OW_m2:H});
  const f=s.lastFlux,E=(f.absorbed+f.heat+f.latentH2O-f.olr)*DAY;assert.ok(Math.abs(energy()-priorE-E)<.002);assert.ok(Math.abs(total()-priorM)<1e-8);
  assert.ok(s.lastSWBand.every((r,i)=>r>=-1e-9&&Math.abs(r+s.lastASRBand[i]-s.lastIncomingBand[i])<1e-8));}
 assert.ok(s.maxClosure<.1&&s.maxPressureMatch<1e-8&&s.maxSensFlux<1e-8);
});


import {gunzipSync} from 'node:zlib';
// use archived JSON, either plain or lossless gzip
const readBlock=f=>{const plain=new URL('./'+f,import.meta.url),gz=new URL('./'+f+'.gz',import.meta.url);return JSON.parse(fs.existsSync(plain)?fs.readFileSync(plain):gunzipSync(fs.readFileSync(gz)));};
test('matched opening, stronger independent RO and pressure but both polar stocks still fail',()=>{
 const a=readBlock('paired.json'),g=a.rows.pairedGray,n=a.rows.spectral;
 assert.equal(g.openingDigest,n.openingDigest);assert.equal(g.years,3);assert.equal(n.years,3);assert.ok(n.pressure.pass&&g.pressure.pass);
 assert.ok(a.RO.models.spectral.all.column.RMSE_K<a.RO.models.pairedGray.all.column.RMSE_K);assert.ok(n.OLRhold<g.OLRhold);
 assert.equal(n.gates.south,false);assert.equal(n.gates.north,false);assert.equal(n.gates.annualOLR,false);assert.equal(n.gates.regionalOLR,false);
 assert.equal(n.energy.spectralTClamped,0);assert.equal(n.energy.spectralPClamped,0);assert.ok(n.energy.maxClosure<.1&&n.energy.maxMass<1e-8);
});
test('independent exact-versus-optical-lag same-state closure and time-step cache guard',()=>{
 const a=readBlock('spectral-check.json');assert.equal(a.days,20);assert.equal(a.results.exact.openingDigest,a.results.lag.openingDigest);assert.equal(a.results.exact.openingDigest,a.results.lagHalf.openingDigest);
 for(const r of Object.values(a.results)){assert.ok(r.independentStepClosureJm2<.1&&r.massClosureMbar<1e-8);assert.equal(r.clampedTemperatures,0);assert.equal(r.clampedPressure,0);}
 assert.ok(a.exactVsLag.surfaceK<.02&&a.exactVsLag.airK<.02&&a.exactVsLag.pressureMbar<.001);
 assert.ok(a.exactVsLagHalf.airK<.2&&a.exactVsLagHalf.pressureMbar<.001);
});

