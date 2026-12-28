import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
import {project,Q11,init3,step3,state3} from './solver.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),fixture=n=>{const f=[n,n+'.gz'].map(f=>path.join(here,f)).find(f=>fs.existsSync(f));return JSON.parse(f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f));};
const src=path.join(project,'docs/research/Q-15/carbon/solver.mjs'),prior=await import(pathToFileURL(src).href),{makePrepare}=await import(pathToFileURL(path.join(project,'docs/research/Q-15/carbon/adapter.mjs')).href),{canonicalQ,mola}=await import(pathToFileURL(path.join(project,'docs/research/Q-11/carbon/run.mjs')).href),q={...canonicalQ,co2:2.83e16/Q11.KG};
const common={legacySW:null,directional:true,spectral:true,opticalLag:true,angularSurface:true,orbit:'modern',n:12,dust:{vis:.3,ir:1.66*.3/2.6,ssa:.93,g:.65,weights:[.5,.5]},solarOperatorTag:'Q16-test-Q15',prepareSolar:makePrepare()};
test('trace-only derivative is bit-identical even when recording all budgets',()=>{
 assert.equal(createHash('sha256').update(fs.readFileSync(src)).digest('hex'),'d59a166a4bec672bc465c956ec41b69b4fcb7242995a4ae08b893bb382c8cd90');
 const a=prior.init3(mola,q,common),b=init3(mola,q,{...common,traceBudget:true});
 for(let i=0;i<30;i++){
  prior.step3(a);step3(b);assert.deepEqual(state3(b),prior.state3(a));
  for(const z of b.traceRows){assert.equal(z.oGround.length,z.ground.length);assert.equal(z.oAir.length,2);assert.equal(z.dAir.length,2);assert.ok(Math.abs(z.m1-z.m0-z.dm)<1e-8);}
 }
});
test('seasonal mass comparator includes no fabricated residual cap and actual source masks',()=>{
 const d=fixture('mass.json'),{north,south,total,compareDaily,observedComparison}=d;
 assert.equal(d.days,687);assert.equal(north.perBandResidual,0);assert.equal(south.perBandResidual,0);
 assert.equal(north.winterSwing,north.max);assert.equal(south.winterSwing,south.max);assert.ok(Math.abs(compareDaily.netAtmosphericMassSwing-compareDaily.netBothCapsSwing)<1e-5);
 assert.ok(compareDaily.maxInventoryResidualMbar<1.1e-6);
 assert.ok(observedComparison.find(x=>x.edge===50).excess>2);
 assert.ok(observedComparison.find(x=>x.name==='HEND S60–90').excess>.6);
 assert.ok(total.min>0);
});
test('exact climate replay and independent energy budget close',()=>{
 const p=fixture('replay.json'),b=fixture('budget.json');
 assert.equal(p.sourceSeriesSHA,'3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0');
 assert.equal(p.localLedgerSHA,b.localLedgerSHA);assert.equal(p.localCount,687*36);assert.ok(p.energy.maxClosure<.1&&p.energy.maxMass<1e-8);
 assert.ok(b.regions.global.annual.residualsWm2.every(v=>v<1e-8));
 const g=b.regions.global.annual.mean;
 assert.ok(Math.abs(g.incoming-g.reflected-g.swGround-g.swLower-g.swUpper)<1e-9);assert.ok(Math.abs(g.lwGround+g.lwLower+g.lwUpper+g.olr)<1e-9);
 const c=b.regions['S50-60'].condensing.mean;assert.ok(c.latentCondensation>0&&c.storageSoilBelow<0&&c.conductionDownward<0&&c.surfaceSensibleGroundToAir<0);
 assert.ok(Math.abs(c.storageSoilEntire+c.storageCO2Sensible-c.latentCondensation-c.surfaceNetInput)<1e-8);
});
test('energy magnitude check is not a fitted heat source',()=>{
 const m=fixture('mechanisms.json');assert.ok(m.peakModelKgM2>280&&m.peakModelKgM2<300);
 assert.ok(m.latentEquivalentExtraCoolingWm2.every(x=>x>3&&x<5));
 assert.ok(m.extraHRelativeToModelMean.every(x=>x>10));assert.ok(m.modelMeanSensibleHeatIntoSurfaceWm2<.4);
});
test('MOLA subgrid pressure contrast preserves exact belt mean',()=>{
 const j=fixture('subgrid.json');assert.equal(j.molaSHA,'991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616');
 for(const b of j.targets)for(const c of b.conditions){
  assert.equal(c.sector.length,12);assert.ok(Math.abs(c.meanSectorPressureRelative-1)<1e-10);
  assert.ok(c.localPixelTfDeltaRange[0]<0&&c.localPixelTfDeltaRange[1]>0);
  assert.deepEqual(c.sector[0].longitudeEast,[-180,-150]);assert.deepEqual(c.sector.at(-1).longitudeEast,[150,180]);
 }
 assert.ok(j.targets.find(b=>b.lat===-52.5).conditions[1].sectorTfDeltaRange[1]>3);
});
