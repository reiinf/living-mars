import test from 'node:test';import assert from 'node:assert/strict';import {connect,brief,snapshotEvents} from './quantities.mjs';import {fractionAt,repartition} from './phase-law.mjs';import {sweep} from './ledger.mjs';
import {resolve,dirname,join} from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';import {existsSync} from 'node:fs';
const m=await connect(),near=(x,y,t)=>assert(Math.abs(x-y)<t,`${x} vs ${y} (±${t})`);
test('independent adjacent-stock interpolation and strict/1 mg/journal boundaries',()=>{
 const e=snapshotEvents(m);
 assert.equal(e.firstAny.utc,'2026-12-27T20:56:14.678Z');assert.equal(e.oneMgOutside.utc,'2026-12-27T20:56:14.698Z');assert.equal(e.oneMgOutside.firstFullAge,65);
 assert.equal(e.stageThreshold.utc,'2026-12-27T23:17:39.372Z');assert.equal(e.stageThreshold.firstFullAge,68);
 assert.equal(e.samples.firstCompleted.wetEntry,null);assert.equal(e.samples.journalCompleted.wetEntry,68);
 near(e.samples.firstCompleted.areaCm2,36.9198091783,1e-8);
});
test('tabular ice curve; monotonic calibrated domain; no arbitrary extrapolation',()=>{
 near(fractionAt(2),.03388,6e-6);near(fractionAt(5),.07865,6e-6);near(fractionAt(10),.13937,1e-6);
 near(fractionAt(21.2),.232,.0003);assert.throws(()=>fractionAt(21.21));assert.throws(()=>fractionAt(-.1));
 for(let d=.002;d<21.2;d+=.002)assert(fractionAt(d)>fractionAt(d-.002));
});
test('instantaneous reroute of known H with fixed vapor, no extra H2O or NaCl',()=>{
 for(const a of [65,68]){
  const x=brief(m.rawAge(a),1,m),y=repartition({...x.waterKgM2,T:x.TgroundC,salt:x.saltKgM2.total,C:.95,pressure:x.pressureMbar});
  near(y.liquid,a===65?1.718553824:2.031089840,5e-9);assert(y.liquid<2.2);assert(y.latentReleaseMJm2>.18);
  near(y.energyResidual,0,1e-10);near(y.waterResidual,0,1e-10);assert.equal(y.vapor,x.waterKgM2.vapor);near(y.solidSalt+y.dissolvedSalt,.24,1e-14);
 }
});
test('candidate independent branch/zero-stock controls and energy monotonicity on all phase regimes',()=>{
 const ctrl=(T,salt,ice=8,liquid=0,vapor=0)=>repartition({T,salt,ice,liquid,vapor,C:.95,pressure:30});
 for(const t of [-50,-21.2,-21,-15,-1,0,1,25]){
  assert.equal(ctrl(t,.24,0,0).liquid,0);let last=-1;
  for(let salt of [0,.001,.02,.1,.24,1]){
    const x=ctrl(t,salt);assert(x.liquid>=last-1e-12);last=x.liquid;
    assert(x.liquid>=0&&x.liquid<=8);near(.95*t,.95*x.T+.334*x.liquid,1e-11);near(x.solidSalt+x.dissolvedSalt,salt,1e-12);
  }
 }
 assert.equal(ctrl(10,0).liquid,8);assert.equal(ctrl(-20,0).liquid,0);
 assert.throws(()=>repartition({ice:1,liquid:0,vapor:0,T:-9,salt:.24,C:.95,pressure:2}));
});
test('canonical three-site heat, transfer, mass, solute and per-species ledgers for one model Earth year',()=>{
 const s=sweep(m,365);assert(Object.values(s.maxResiduals).every(v=>v<1e-8));
});
test('0.9.15 and experimental engine trees preserve V6; candidate V7 independently compared with H-pair', {skip:!process.env.V7_ROOT},async()=>{
 const v=await connect(process.env.V7_ROOT,false,'world-v7-candidate.json'),v6compat=await connect(process.env.V7_ROOT,true);
 for(const d of [0,1.3,42.98,44,64.9,65,68,70,75,180,180.8,998])assert.deepEqual(v6compat.rawAge(d),m.rawAge(d),'V6 unswitched');
 const e=snapshotEvents(v);assert.equal(e.oneMgOutside.firstFullAge,70);assert.equal(e.stageThreshold.firstFullAge,75);
 const x=v.rawAge(65).hydrology.sites[1];near(x.liquid,1.70316463581,1e-8);assert.equal(x.diagnostics.exposedLiquidKgM2,0);
 const impl=await import(pathToFileURL(join(resolve(process.env.V7_ROOT),'src/nacl-liquidus.js')).href);
 for(const temp of [-45,-21.2,-21.1,-15,-8.7,-2,-.01,0,2,12])for(const ice of [.03,2,24])for(const salt of [0,.001,.24]){
   const C=.95,liquid=ice*.1,s={T:temp,ice:ice-liquid,liquid,vapor:.009,salt,C,pressure:50};
   const u=repartition(s),v=impl.binaryEquilibrate(ice,C*s.T+.334*liquid,C,.334,salt);near(u.liquid,v,5e-10);
 }
});
