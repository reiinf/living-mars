import test from 'node:test';
import assert from 'node:assert/strict';
import {runLongCycleChemistry as run,elementAndChargeAmounts as tally,
  CHEM_REACTIONS as RX,CHECKPOINT_YEARS,LONG_CHEM_DEFAULTS as D} from '../src/long-cycle-chemistry.js';
const near=(x,y,tol=1e-10)=>assert.ok(Math.abs(x-y)<=tol,`${x} != ${y} (tol ${tol})`);
const carbonate=s=>s.caco3+s.cement;
const seasonal=run(),one=run({regime:'single'}),closed=run({outletBlockedByMol:0.012});

test('each formal forward/reverse transfer preserves all six elements and charge',()=>{
  for (const row of Object.values(RX)) for (const error of Object.values(tally(row))) assert.equal(error,0);
  assert.equal(2*RX.redox.magnetite,2*RX.redox.h2); // 2 Fe(II) -> Fe(III) fund two e-/H₂
  assert.equal(RX.weather.ca*2,RX.weather.bicarbonate);
});
test('same ice with no thaw, no water at all, and no latent heat each give strict zero reaction',()=>{
  for (const overrides of [{regime:'dry'},{waterMol:0},{phaseBudgetJ:0}]) {
    const s=run(overrides);assert.equal(s.total.redox,0);assert.equal(s.total.weather,0);
    assert.equal(s.total.precip,0);assert.equal(s.total.dissolve,0);assert.equal(s.latentInJ,0);
    assert.equal(s.firstCarbonateYear,null);assert.equal(s.firstSealYear,null);
  }
});
test('a disconnect is not a lack of seasonal energy; no rock contact, no reaction',()=>{
  const r=run({initialOpening:0});assert.ok(r.latentInJ>1e6);
  assert.equal(r.total.redox+r.total.precip+r.total.weather+r.total.dissolve,0);
  assert.equal(r.firstSealYear,null);
});
test('one wet pulse leaves minerals and H₂; they do not rise on their own under cold',()=>{
  assert.equal(one.points[0].stocks.h2,seasonal.points[0].stocks.h2);
  assert.ok(one.final.h2>0);assert.ok(one.final.cement>0);
  for (const p of one.points.slice(1)) {
    assert.equal(p.gainH2Mol,0);assert.equal(p.wetDays,0);assert.equal(p.reprecipitatedMol,0);
    assert.deepEqual(p.stocks,one.points[0].stocks);assert.equal(p.latentInJ,0);
  }
});
test('repeatable seasonal cycles alter finite fresh rock and leave an inherited state',()=>{
  assert.deepEqual(seasonal.points.map(r=>r.year),CHECKPOINT_YEARS);
  assert.deepEqual(seasonal,run());
  assert.equal(seasonal.firstCarbonateYear,1);assert.equal(seasonal.firstSealYear,null);
  assert.ok(seasonal.final.h2>one.final.h2*20);
  assert.ok(seasonal.final.h2<D.feoMol/3);
  assert.ok(seasonal.points.at(-1).gainH2Mol<seasonal.points[0].gainH2Mol/1000);
  near(seasonal.final.cement,D.protectedVolumeMol);
  assert.ok(seasonal.points.at(-1).opening>0);
  assert.equal(seasonal.chemicalFreeEnergyJ,null);assert.equal(seasonal.chemicalHeatJ,null);
});
test('compare identical prescribed wet dose, distinguish annual turnover from net growth',()=>{
  const constant=run({regime:'isodose'});
  for(let i=0;i<seasonal.points.length;i++) near(seasonal.points[i].wetDays,constant.points[i].wetDays,1e-8);
  const a=seasonal.points.at(-1),b=constant.points.at(-1);
  assert.ok(a.redissolvedMol>0.015 && a.reprecipitatedMol>0.015);
  assert.ok(Math.abs(a.carbonateNetMol)<1e-5);
  assert.ok(b.redissolvedMol<1e-6 && b.reprecipitatedMol<1e-5);
  assert.ok(seasonal.total.precip>20 && carbonate(seasonal.final)<D.silicateMol);
});
test('narrow fracture seals from precipitation; open reserve is not exhausted',()=>{
  assert.equal(closed.firstSealYear,2);
  assert.ok(closed.final.feo>0.96*D.feoMol);
  for (const p of closed.points.filter(p=>p.year>=3)) {assert.equal(p.opening,0);assert.equal(p.gainH2Mol,0);}
  assert.ok(closed.points.at(-1).redissolvedMol<1e-12);
  const noCement=run({outletBlockedByMol:0.012,captureFraction:0});
  assert.equal(noCement.firstSealYear,null);assert.equal(noCement.points.at(-1).opening,1);
});
test('conditional kinetics do not create missing reactants or free hydrogen',()=>{
  const noFe=run({feoMol:0}),noC=run({co2Mol:0}),noCa=run({silicateMol:0}),noFeRx=run({kFe:0});
  assert.equal(noFe.final.h2,0);assert.ok(carbonate(noFe.final)>0);
  assert.ok(noC.final.h2>0);assert.equal(carbonate(noC.final),0);assert.equal(noC.final.co2,0);
  assert.equal(carbonate(noCa.final),0);assert.equal(noCa.final.ca,0);
  assert.equal(noFeRx.final.h2,0);assert.equal(noFeRx.final.feo,D.feoMol);
  assert.ok(run({kFe:0.02}).final.h2<0.7*seasonal.final.h2);
});
test('atomic, ionic, free-water and phase-enthalpy accounting closes for all regimes',()=>{
  for (const r of [one,seasonal,closed,run({regime:'isodose'}),run({phaseBudgetJ:100000}),
    run({waterMol:0.003,feoMol:20,silicateMol:5,co2Mol:1,phaseBudgetJ:15})]) {
    assert.ok(r.maxElementResidualMol<1e-9);assert.ok(r.maxChargeResidualMol<1e-12);
    assert.ok(r.maxPhaseResidualJ<1e-6);
    for(const p of r.points) for(const n of Object.values(p.stocks)) assert.ok(Number.isFinite(n)&&n>=-1e-12);
    const v=r.final,t=r.total;
    near(r.initial.H/2-(v.ice+v.water+v.vapor),t.redox+t.weather+t.dissolve-t.precip,1e-8);
    near(v.h2,t.redox);near(carbonate(v),t.precip-t.dissolve,1e-8);
    near(v.ca*2,v.bicarbonate);
    assert.ok(r.latentOutJ>=0 && r.latentInJ>=0);
  }
  for(const p of run({phaseBudgetJ:1000}).points) assert.ok(p.latentInJ<=1000+1e-8);
});
test('budget interruption: no latent-energy deficit silently turns ice to water or vapor',()=>{
  let limited=run({phaseBudgetJ:100000,years:1});
  assert.ok(limited.points[0].gainH2Mol>0 && limited.points[0].gainH2Mol<seasonal.points[0].gainH2Mol);
  assert.ok(limited.points[0].wetDays>seasonal.points[0].wetDays);
  assert.ok(limited.final.water<1e-12 && limited.final.vapor<1e-12);
});
test('time refinement resolves phase boundaries and agrees at short and long horizons',()=>{
  const [a,b,c]=[60,15,5].map(minutes=>run({years:1,stepsPerYear:Math.ceil(686.98*24*60/minutes)}));
  near(a.final.h2,c.final.h2,2e-8);near(carbonate(a.final),carbonate(c.final),3e-6);
  assert.ok(Math.abs(carbonate(b.final)-carbonate(c.final))<Math.abs(carbonate(a.final)-carbonate(c.final)));
  const fine=run({stepsPerYear:480});
  for(let i=0;i<fine.points.length;i++){
    near(seasonal.points[i].stocks.h2,fine.points[i].stocks.h2,1.1e-4);
    near(carbonate(seasonal.points[i].stocks),carbonate(fine.points[i].stocks),6e-4);
  }
  assert.equal(run({outletBlockedByMol:.012,stepsPerYear:480,years:5}).firstSealYear,2);
});
test('invalid inputs never silently activate a scenario',()=>{
  for (const c of [{years:0},{regime:'living'},{initialOpening:1.1},{co2HalfMol:0},
    {feoMol:Infinity},{waterMol:-1},{phaseBudgetJ:NaN},{stepsPerYear:0},{newInput:12}])
    assert.throws(()=>run(c));
});
