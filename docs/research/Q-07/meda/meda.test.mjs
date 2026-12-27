import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {SIGMA,SOL,filled,boundary,dryColumn,curves,study,periodic} from './run.mjs';
const read=n=>JSON.parse(fs.readFileSync(new URL(n,import.meta.url),'utf8'));
const data=read('./bins.json'),m=read('./sources.json'),screen=read('./screen.json'),r=read('./results.json');
test('Targets are dry Jezero brightness temperature only, calibration and validation do not overlap',()=>{
 assert.deepEqual(data.train,[30,31]);assert.deepEqual(data.holdout,[34,35]);assert.ok(!data.train.some(s=>data.holdout.includes(s)));
 assert.deepEqual(Object.keys(data.sols).filter(s=>data.sols[s].groundK),['30','31','34','35']);
 const targets=m.filter(x=>x.product==='CAL_TIRS');
 assert.equal(targets.length,4);const t=targets.filter(x=>data.train.includes(x.sol)),v=targets.filter(x=>data.holdout.includes(x.sol));
 assert.ok(t.every(a=>v.every(b=>Date.parse(a.stopUtc)<Date.parse(b.startUtc))));
 assert.ok(m.every(s=>s.url.startsWith('https://atmos.nmsu.edu/PDS/')&&/^\w{64}$/.test(s.sha256)&&s.records>0));
 assert.ok(m.every(x=>typeof x.lid==='string'&&typeof x.version==='string'));
});
test('No geometry-unknown record is counted as a clean observation',()=>{
 for(const s of data.train.concat(data.holdout)){
  const src=m.find(x=>x.sol===s&&x.product==='CAL_TIRS');assert.equal(src.counts.strictTarget||0,0);
  assert.equal(src.flags.WHEEL_OUTSIDE_TIRS_DOWNWARD_LOOKING_FOV.missing,src.records);
  const sky=m.find(x=>x.sol===s&&x.product==='DER_TIRS');assert.equal(sky.flags.RSM_HEAD_OUTSIDE_TIRS_UPWARD_LOOKING_FOV[0],sky.records);
  assert.ok(!filled(data.sols[s],'skyStrictW'));
 }
 for(const s of screen.sols) assert.equal(screen.hoursWithAtLeast30Rows[s]['both-clear'],0);
 assert.equal(r.cleanIndependentValidation,false);
});
test('Pressure source uncertainty is explicitly missing; no invention of pressure sigma',()=>{
 const ps=m.filter(x=>x.product==='DER_PS');assert.equal(ps.length,6);
 assert.ok(ps.every(x=>x.counts.pressureSigmaMissing>0));assert.ok(ps.every(x=>data.sols[x.sol].pPa.filter(Boolean).length>20));
});
test('Physical scale, unit and coverage of forcing and target; no synthetic targets',()=>{
 for(const [name,ch] of Object.entries(data.sols)){
  assert.ok(filled(ch,'top7W').maxGapHours<3&&filled(ch,'airK').maxGapHours<3);
  assert.ok(ch.airK.filter(Boolean).every(([h,k,n])=>h>=0&&h<24&&k>150&&k<300&&Number.isInteger(n)&&n>=30));
  if(ch.groundK){const pred=r.metrics[name];assert.equal(pred.bins,ch.groundK.filter(Boolean).length);
    assert.ok(pred.pairs.every(([h,o])=>ch.groundK.some(x=>x&&Math.abs(h-x[0])<1.1e-5&&Math.abs(o-x[1])<1.1e-5)));}
 }
});
test('Radiation fallback and sensible coefficient independent from ground, no phantom clean LW',()=>{
 const a=data.sols[34],f=boundary(a),other=boundary({...a,groundK:Array(48).fill([13,348,200,348,348]),skyReportedW:a.skyReportedW.map(x=>x&&[x[0],162,...x.slice(2)])});
 for(const t of [2.4,6,12,16,23]){const p=f(t);assert.equal(p.lw,.2*SIGMA*p.airK**4);assert.deepEqual(other(t),p);
 assert.ok(p.sw>=0&&p.sw<620);assert.ok(p.h>0&&p.h<1);assert.ok(p.pressurePa>600&&p.pressurePa<850);}
});
test('Uniform radiative equilibrium and signed energy ledger',()=>{
 const m=dryColumn(325,{initialK:214}),f={sw:0,lw:SIGMA*214**4,airK:214,h:.14};
 for(let i=0;i<150;i++)assert.ok(Math.abs(m.step(f)-214)<1e-8);
 m.step({...f,sw:200});assert.ok(m.T[0]>214);assert.ok(m.stats().netEnergyJ>0);assert.ok(m.stats().maxStepResidual<1e-5);
});
test('Independent scalar boundary preserves energy and disjoint-sol continuity under real forcing',()=>{
 const c=curves(data,r.selectedGamma,{steps:480,spin:70});
 assert.ok(c.ledger.maxStepResidual<1e-4);assert.ok(Math.abs(c.ledger.cumulativeResidual)<.1);
 for(let sol=31;sol<36;sol++)assert.equal(c.temps[sol][0][1],c.temps[sol-1].at(-1)[1]);
 for(const s of data.holdout){const x=r.metrics[s].pairs[1];assert.ok(Math.abs(periodic(c.temps[s],x[0])-x[2])<.001);}
});
test('Perturbing heldout target does not alter fit or forecast; persisted report repeats',()=>{
 const d=structuredClone(data);
 for(const s of d.holdout)for(const x of d.sols[s].groundK)if(x)x[1]+=42;
 const a=study(d);assert.equal(a.selectedGamma,r.selectedGamma);assert.deepEqual(a.trainGrid,r.trainGrid);
 for(const s of d.holdout){assert.deepEqual(a.metrics[s].pairs.map(x=>x[2]),r.metrics[s].pairs.map(x=>x[2]));
 assert.ok(Math.abs((a.metrics[s].biasK-r.metrics[s].biasK)+42)<.00003);}
 assert.deepEqual(study(data),r);
});
