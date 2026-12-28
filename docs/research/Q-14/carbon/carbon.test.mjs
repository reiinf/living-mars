import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';import {createHash} from 'node:crypto';
import {project,Q11,init3,step3,state3,surfaceState} from './solver.mjs';
import {baseCfg,prior,priorSHA,readFixture} from './fixed.mjs';
const src=path.join(project,'docs/research/Q-13/carbon/solver.mjs'),original=await import(pathToFileURL(src).href),{canonicalQ,mola}=await import(pathToFileURL(path.join(project,'docs/research/Q-11/carbon/run.mjs')).href);
const {G,L,CP,TR,sumQ,caps,DAY,KG}=Q11,q={...canonicalQ,co2:2.83e16/KG},here=path.dirname(fileURLToPath(import.meta.url));
const fixture=n=>readFixture([n,n+'.gz'].map(f=>path.join(here,f)).find(f=>fs.existsSync(f)));
test('exact source and published Q13 baseline locked',()=>{assert.equal(createHash('sha256').update(fs.readFileSync(src)).digest('hex'),'cc071fe8dc38eb56bafa40d956e246e8a1e83fb350b1e4d9ced1859717ec94ba');assert.equal(prior.rows.spectral.openingDigest,'329dee0dbe6be4e35dbe63e28202ca0b1de4450dbb51927281af8428c9cfeaa1');assert.equal(priorSHA.length,64);});
test('new explicit optical input does not affect default old dynamics',()=>{
 const cfg={...baseCfg,orbit:'modern',n:12,dust:{vis:.3,ir:1.66*.3/2.6,ssa:.93,g:.65,weights:[.5,.5]}};
 const a=original.init3(mola,q,cfg),b=init3(mola,q,cfg);
 for(let i=0;i<60;i++){original.step3(a);step3(b);assert.deepEqual(state3(b),original.state3(a));}
});
test('surface hook independent SW optical weight and LW emissivity; rejects invalid',()=>{
 const b={lat:70,lo:65,hi:75},g={m:9,ab:.23,ai:.39,ei:.84};
 const state=surfaceState(b,g,90);assert.equal(state.frostFraction,.9);assert.equal(state.lwFrostFraction,.9);
 const z=surfaceState(b,g,90,{surfaceOptics:x=>({frostFraction:.4,iceEmissivity:.88})});
 assert.equal(z.frostFraction,.4);assert.equal(z.lwFrostFraction,.9);assert.ok(Math.abs(z.eps-(.88*.9+.96*.1))<1e-15);assert.ok(Math.abs(z.albedo-(.23*.6+.39*.4))<1e-15);
 assert.throws(()=>surfaceState(b,g,90,{surfaceOptics:()=>({frostFraction:1.01})}),/bound/);
});
test('optics-only perturbation, independent mass and energy closure for 60 days',()=>{
 const s=init3(mola,q,{...baseCfg,orbit:'modern',n:12,dust:{vis:.3,ir:1.66*.3/2.6,ssa:.93,g:.65,weights:[.5,.5]},surfaceOptics:x=>({bareAlbedo:.9*x.bareAlbedo,frostFraction:1-Math.exp(-x.CO2iceKgM2/4.08),iceEmissivity:x.lat>0?.89:.91})});
 const energy=()=>s.bands.reduce((a,g,i)=>{const c=s.cols[i],at=s.layer[i];return a+g.w*(c.C.reduce((z,v,j)=>z+v*(c.T[j]-TR),0)+CP*c.m*(c.T[0]-TR)-L*c.m+sumQ(s.q)*100/G*CP*g.pFactor*((at[0]+at[1])/2-TR));},0);
 const total=()=>sumQ(s.q)+caps(s).reduce((a,b)=>a+b,0);const m0=total();
 for(let i=0;i<60;i++){const E=energy();step3(s);const z=s.lastFlux;assert.ok(Math.abs((energy()-E)-(z.absorbed-z.olr)*DAY)<.1);assert.ok(Math.abs(total()-m0)<1e-8);}
});
test('fixed-state control separates attribution bounds from potential physical input',()=>{
 const d=fixture('attribution-sw.json'),r=d.results;
 assert.equal(d.sourceSHA,priorSHA);assert.equal(d.days,Q11.YEAR-1);
 assert.ok(r.bareUncertaintyLow.ASR>r.baseline.ASR&&r.bareUncertaintyHigh.ASR<r.baseline.ASR);
 assert.ok(r.opticallyNoFrost.ASR>r.baseline.ASR&&r.opticallyNoFrost.ASR-r.baseline.ASR<1);
 assert.ok(r.lowBareNoFrostBound.ASR<109.3);
 for(const x of Object.values(r))assert.ok(Math.abs(x.ASR-(x.surfaceAbsorbed+x.lowerAbsorbed+x.upperAbsorbed))<1e-8&&x.maxClosureWm2<1e-8);
});

test('separate broadband emissivity, inferred albedo and grain sensitivities on fixed-state',()=>{
 const r=fixture('ice-fixed.json').results;
 assert.equal(r.epsOnly.ASR,r.baseline.ASR);
 assert.ok(r.epsOnly.olr>r.baseline.olr&&r.epsOnly.olr-r.baseline.olr<.06);
 assert.equal(r.frostOptics.olr,r.epsOnly.olr);
 for(const v of Object.values(r))assert.ok(v.maxClosureWm2<1e-8&&v.maxOLRClosure<1e-8);
});
test('independent source coarse map is not a global energy cure',()=>{
 const r=fixture('map-fixed.json');assert.equal(r.sourceSHA,priorSHA);
 assert.ok(r.results.coarseSurface.ASR-r.results.baseline.ASR>.1&&r.results.coarseSurface.ASR-r.results.baseline.ASR<.4);
 assert.ok(r.results.coarseSurface.maxClosureWm2<1e-8);
});
test('single paired modern branch preserves opening and worsens cap gate despite valid closure',()=>{
 const d=fixture('epsilon-pair.json'),r=d.rows.epsilonOnly,b=prior.rows.spectral;
 assert.equal(d.openingSHA,b.openingDigest);assert.equal(d.baselineSeries,b.seriesSHA256);assert.equal(r.openingDigest,b.openingDigest);
 assert.equal(d.RO.n,64);assert.ok(d.RO.epsilonOnly.all.column.RMSE_K<7);
 assert.ok(r.gates.closure&&r.gates.pressure&&!r.gates.annualOLR&&!r.gates.regionalOLR&&!r.gates.north&&!r.gates.south);
 assert.ok(r.cPeak[0].peakE15>b.cPeak[0].peakE15&&r.cPeak[1].peakE15>b.cPeak[1].peakE15);
 assert.ok(r.energy.maxClosure<.1&&r.energy.maxMass<1e-8&&r.energy.spectralTClamped===0&&r.energy.spectralPClamped===0);
});
