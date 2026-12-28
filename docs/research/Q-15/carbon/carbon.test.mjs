import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
import {project,Q11,init3,step3,state3,prepareGeometry,surfaceState,angularAlbedo} from './solver.mjs';
import {makePrepare,makePrepareReference,sourceSHA} from './adapter.mjs';
const src=path.join(project,'docs/research/Q-14/carbon/solver.mjs'),original=await import(pathToFileURL(src).href),{canonicalQ,mola}=await import(pathToFileURL(path.join(project,'docs/research/Q-11/carbon/run.mjs')).href);
const {G,L,CP,TR,sumQ,caps,DAY,KG}=Q11,q={...canonicalQ,co2:2.83e16/KG},here=path.dirname(fileURLToPath(import.meta.url));
const fixture=n=>{const f=[n,n+'.gz'].map(f=>path.join(here,f)).find(f=>fs.existsSync(f));return JSON.parse(f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f));};
const common={legacySW:null,directional:true,spectral:true,opticalLag:true,angularSurface:true,orbit:'modern',n:12,dust:{vis:.3,ir:1.66*.3/2.6,ssa:.93,g:.65,weights:[.5,.5]}};
const same=(a,b,tol=1e-9)=>{for(const k of ['incoming','surfaceAbsorbed','reflected','directAtGround','diffuseAtGround'])assert.ok(Math.abs(a[k]-b[k])<tol,k);for(let i=0;i<a.layerAbsorbed.length;i++)assert.ok(Math.abs(a.layerAbsorbed[i]-b.layerAbsorbed[i])<tol);};
test('exact source and default Q14 solver regression, inactive hook',()=>{
 assert.equal(createHash('sha256').update(fs.readFileSync(src)).digest('hex'),'c8ce09aaddf78847426c0911fc51aa7747bed4a2b8ad45aa0ba6adc592054dac');
 const a=original.init3(mola,q,common),b=init3(mola,q,common);
 for(let i=0;i<30;i++){original.step3(a);step3(b);assert.deepEqual(state3(b),original.state3(a));}
});
test('daily adapter with zero cutoff exactly matches peer compact solution',()=>{
 const s=init3(mola,q,common),prepare=makePrepare({minMu:0}),ref=makePrepareReference();
 for(let i=2;i<10;i+=2)for(const t of [.07,.3,1.4]){
  const band=s.bands[i],A=angularAlbedo(surfaceState(band,{...s.cols[i],m:2},90));
  const p={band,declinationRad:.35,Snormal:586.2,normalizeTo:100,layers:[{tauVis:.3*t,omega:.93,g:.65},{tauVis:.7*t,omega:.93,g:.65}]};
  same(prepare(p)(A),ref(p)(A));
 }
});
test('near horizon fallback preserves same geometry and ledger',()=>{
 const s=init3(mola,q,common),band=s.bands[7],declinationRad=.03,Snormal=586.2,normalizeTo=90,layers=[{tauVis:.2,omega:.93,g:.65},{tauVis:.4,omega:.93,g:.65}];
 const p={band,declinationRad,Snormal,normalizeTo,layers};
 // Larger diagnostic cutoff ensures mixed old/new rays for this independent test.
 const z=makePrepare({minMu:.5})(p)(angularAlbedo(surfaceState(band,s.cols[7],90)));
 const rays=prepareGeometry(band,declinationRad),w=r=>r.reduce((a,b)=>a+b.mu*b.weight,0);
 assert.ok(Math.abs(z.fallbackIncoming-normalizeTo*w(rays.filter(r=>r.mu<.5))/w(rays))<1e-9);
 assert.ok(Math.abs(z.incoming-normalizeTo)<1e-9&&Math.abs(z.residual)<1e-9);
 const zero=makePrepare()({...p,normalizeTo:0})(.3);assert.equal(zero.incoming,0);assert.equal(zero.surfaceAbsorbed,0);
});
test('new solar transfer independent conservative mass and energy ledger',()=>{
 const s=init3(mola,q,{...common,prepareSolar:makePrepare(),solarOperatorTag:'Q15-test'});
 const energy=()=>s.bands.reduce((a,g,i)=>{const c=s.cols[i],at=s.layer[i];return a+g.w*(c.C.reduce((z,v,j)=>z+v*(c.T[j]-TR),0)+CP*c.m*(c.T[0]-TR)-L*c.m+sumQ(s.q)*100/G*CP*g.pFactor*((at[0]+at[1])/2-TR));},0);
 const total=()=>sumQ(s.q)+caps(s).reduce((a,b)=>a+b,0);const m0=total();
 for(let i=0;i<60;i++){
  const E=energy();step3(s);const z=s.lastFlux;
  assert.ok(Math.abs((energy()-E)-(z.absorbed-z.olr)*DAY)<.1);assert.ok(Math.abs(total()-m0)<1e-8);
  const x=s.bands.reduce((a,g,i)=>a+g.w*s.lastSWAbsorbedBand[i].reduce((x,y)=>x+y,0),0);assert.ok(Math.abs(x-z.absorbed)<1e-8);
 }
});
test('frozen-state input domain and full budget match prior old reference',()=>{
 const d=fixture('domain.json'),j=fixture('same-state.json'),o=j.results.old,n=j.results.new,b=j.fullOldReference;
 assert.equal(d.sourceSHA,j.sourceSHA);assert.equal(j.sourceVerticalSHA,sourceSHA);assert.equal(j.samples.length,686);
 for(const k of ['incoming','reflected','ASR','surface','lower','upper'])assert.ok(Math.abs(o[k]-b[k])<1e-8,k);
 assert.ok(d.coverage.muBelowPoint01.insolation<.0001);
 assert.ok(Math.abs(o.incoming-n.incoming)<1e-8);
 assert.ok(Math.abs(n.ASR-(n.surface+n.lower+n.upper))<1e-8);
 for(const v of [o,n])assert.ok(v.maxClosureWm2<1e-8&&v.minFraction>=-1e-10&&v.maxFraction<=1.0000000001);
});
test('coupled pure-operator branch uses exactly published opening, bounded domain',()=>{
 const j=fixture('climate.json'),r=j.rows.verticalSW,b=fixture('same-state.json');
 assert.equal(j.openingSHA,'329dee0dbe6be4e35dbe63e28202ca0b1de4450dbb51927281af8428c9cfeaa1');assert.equal(r.openingDigest,j.openingSHA);
 assert.equal(j.sourceVerticalSHA,sourceSHA);assert.equal(b.sourceVerticalSHA,sourceSHA);assert.equal(j.RO.n,64);
 assert.ok(r.energy.maxClosure<.1&&r.energy.maxMass<1e-8&&r.energy.spectralTClamped===0&&r.energy.spectralPClamped===0);
 assert.ok(r.solarFallbackFraction<.0001);
 assert.ok(Math.abs(r.ASR-r.solarPartition.global.reduce((a,b)=>a+b,0))<1e-8);
});
test('source profiles are sparse and uncertain sign; no hidden global profile replacement',()=>{
 const d=fixture('profile-fixed.json'),r=d.results;
 assert.equal(d.verticalSHA,sourceSHA);assert.equal(d.sourceSHA,fixture('same-state.json').sourceSHA);
 assert.ok(r.strict.insolationCoverage<.002&&r.conditional.insolationCoverage<.01&&r.strict.nDayBands>0);
 for(const v of Object.values(r)){
  const a=v.annualEquivalentSparseDeltaWm2;assert.ok(Math.abs(a.reduce((a,b)=>a+b,0))<1e-8);
  assert.ok(Math.abs(a[0])<1e-5&&Math.abs(a[1])<1e-5);
 }
 assert.ok(r.conditionalNoLowerExtension.annualEquivalentSparseDeltaWm2[2]<0&&r.conditionalDoubledLowerExtension.annualEquivalentSparseDeltaWm2[2]>0);
});
