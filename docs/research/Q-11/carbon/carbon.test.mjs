import assert from 'node:assert/strict';import test from 'node:test';import fs from 'node:fs';import {init2,step2,replaceAir,state2,CP,TR,L,G,DAY,caps,sumQ} from './twolayer.mjs';import {mola,canonicalQ} from './run.mjs';
const read=f=>JSON.parse(fs.readFileSync(new URL('./'+f,import.meta.url))),add=(a,b)=>a+b;
test('independent discrete sensible/latent energy after CO2 changing mass and an explicit water energy boundary',()=>{
 let s=init2(mola,canonicalQ),checkE=()=>s.bands.reduce((a,g,i)=>{const c=s.cols[i];return a+g.w*(c.C.reduce((z,v,j)=>z+v*(c.T[j]-TR),0)+CP*c.m*(c.T[0]-TR)-L*c.m+sumQ(s.q)*100/G*CP*g.pFactor*(s.air[i]-TR));},0);
 const total=()=>sumQ(s.q)+caps(s).reduce(add,0),w=Array(s.N).fill(0);w[2]=-.3;w[33]=.3;
 for(let d=0;d<700;d++){if(d===300){const before=checkE(),H=replaceAir(s,{...s.q,co2:s.q.co2+.8});assert.ok(Math.abs(checkE()-before-H)<2e-6);}
  const priorE=checkE(),priorM=total();step2(s,{heatW:d===301?2:0,latentH2OW_m2:w});
  const f=s.lastFlux,E=(f.absorbed+f.heat+f.latentH2O-f.olr)*DAY;assert.ok(Math.abs(checkE()-priorE-E)<.001);assert.ok(Math.abs(total()-priorM)<1e-8);assert.ok(Math.abs(f.diff)<1e-12);assert.ok(s.cols.every(c=>c.m>=0));}
 assert.ok(s.maxClosure<.1&&s.maxPressureMatch<1e-8&&s.maxSensFlux<1e-8);assert.equal(state2(s).band.length,36);
});
test('with phase disabled, no dry CO2 appears on land even if very cold',()=>{let s=init2(mola,canonicalQ,{phase:false});for(let i=0;i<365;i++)step2(s);assert.deepEqual(caps(s),[0,0]);assert.equal(sumQ(s.q),sumQ(canonicalQ));});
test('modern observations discriminate redistribution: D=0 matches P but fails caps; unchanged sameD improves P yet fails independent holdout',()=>{
 const original=read('modern.json'),m=JSON.parse(fs.readFileSync(new URL('../../Q-12/audit/erratum/modern-corrected.json',import.meta.url)));assert.deepEqual(original.sameD.ro.map(r=>r.ls),[100.4,63.4]);assert.equal(m.q10.pass.pressure,false);assert.equal(m.sameD.pass.pressure,true);assert.equal(m.sameD.pass.south,false);assert.equal(m.sameD.pass.olr,true);assert.deepEqual(m.sameD.ro.map(r=>r.ls),[185.26,185.49]);assert.deepEqual(m.sameD.ro.map(r=>r.localTime),[13.951,13.287]);assert.ok(m.sameD.ro.every(r=>Math.abs(r.modelColT-178.67249021192305)<1e-8));assert.equal(m.zeroD.pass.pressure,true);assert.equal(m.zeroD.pass.south,false);assert.equal(m.estm.pass.pressure,false);
});
test('VIII not retuned; external-source closure and no pressure-linked polar pumping in all runs',()=>{
 const a=read('world.json');assert.equal(a.meta.endHeat,1585);assert.ok(a.dry.maxSourceClosureMbar<1e-10);assert.ok(a.sameD.lastYear.swing>1);assert.ok(a.noImpact.lastYear.swing>.2);assert.equal(a.noImpact.sourceIntegratedMbar,0);assert.equal(a.noImpact.heatInjectedJm2,0);
 assert.ok(Math.abs(a.sameD.deepEnd-a.dry.deepEnd)<1e-10);
 for(const [k,v] of Object.entries(a)){if(k==='meta')continue;assert.ok(v.res0.species<1e-8&&v.maxEnergyJm2<.1);assert.equal(v.heatUsedAfterBaseline,0);assert.ok(v.samples.every(s=>Number.isFinite(s.controlTC)));}
 assert.equal(a.noHeat.heatInjectedJm2,0);
});
test('same simulated horizon, half-day and doubled latitude resolution do not destroy seasonal effect',()=>{
 const a=read('world.json');assert.ok(Math.abs(a.sameDShort.lastYear.swing-a.refined.lastYear.swing)<.02);assert.ok(Math.abs(a.weak.lastYear.swing-a.weakRefined.lastYear.swing)<.03);
});
