import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';
import {MAX_DEP,MAX_WT,wtAtDepression,binaryMeltPoint,binaryEquilibrate} from '../src/nacl-liquidus.js';
import {createWorld,DAY} from '../src/world.js';import {stepHydrology,diagnoseHydrology} from '../src/hydrology.js';
import {audit} from '../docs/research/Q-08/nacl-v7-check.mjs';
const near=(x,y,e)=>assert(Math.abs(x-y)<=e,x+' != '+y);const v7=JSON.parse(fs.readFileSync(new URL('../data/world-v7-candidate.json',import.meta.url)));
test('released VII equals frozen genesis candidate; VI remains an independently runnable control',()=>{
 const live=JSON.parse(fs.readFileSync(new URL('../docs/research/frozen-v7/data/world.json',import.meta.url))),vi=JSON.parse(fs.readFileSync(new URL('../docs/research/Q-08/v6-world.json',import.meta.url)));
 assert.deepEqual(live,v7);for(const field of ['schema','worldId','seed','epoch','genesis','geology'])assert.deepEqual(live[field],vi[field]);
 assert(live.chapters.length===1&&live.chapters[0].fromDay===0&&live.chapters[0].heat===vi.chapters[0].heat&&live.chapters[0].volatiles===vi.chapters[0].volatiles);
 const zero=s=>{const w=createWorld(s);return w.sample(w.epoch);};const v=zero(live),old=zero(vi);assert.deepEqual(v.atmosphere.state,old.atmosphere.state);assert.equal(v.living,0);
});
test('Bodnar (1993) rounded table points, unit fraction and sub-eutectic cutoff, not generic saturation',()=>{
 for(const [d,percent] of [[0,0],[1,1.74],[4,6.45],[5,7.86],[10,13.94],[15,18.63],[20,22.38],[21,23.05]])near(100*wtAtDepression(d),percent,.0051);
 for(let d=0;d<=21.19;d+=.05){const w=wtAtDepression(d);near(binaryMeltPoint(1-w,w),-d,1e-10);}
 assert.throws(()=>wtAtDepression(21.3));assert.throws(()=>wtAtDepression(-.2));assert.throws(()=>wtAtDepression(NaN));near(100*MAX_WT,23.177919296,1e-10);assert.equal(binaryMeltPoint(0,1),-MAX_DEP);assert.equal(binaryMeltPoint(0,0),0);
});
test('finite salt and energy: actual V6 age65 at fixed H & vapor independently freezes ~548 g; pure/empty controls',()=>{
 const C=.95,Lf=.334,wet=2.2664556565209213,T=-8.671170991138467,upper=wet+21.715126330280558,h=C*T+Lf*wet,q=binaryEquilibrate(upper,h,C,Lf,.24);
 near(q,1.718554,.00001);near((h-Lf*q)/C,-8.47854,.00001);near((h-Lf*q)/C,binaryMeltPoint(q,.24),1e-10);
 near(binaryEquilibrate(2,.167,1,.334,0),.5,1e-13);near(binaryEquilibrate(0,-10,1,.334,0),0,1e-13);
});
test('sample, step and all date-specific diagnostics use same curve, never rewrites older climate histories',()=>{
 const w=createWorld(v7);const a=w.sample(w.epoch+65*DAY),f=w.sample(w.epoch+64.5*DAY).hydrology.sites[1];assert.equal(a.daily.engine,'climate-v7');assert(a.atmosphere.escapeMethod);
 near(a.hydrology.sites[1].liquid,1.70316463581,1e-8);assert.equal(a.hydrology.sites[1].diagnostics.exposedLiquidKgM2,0);
 near(f.diagnostics.meltPointC,binaryMeltPoint(f.liquid,.24),1e-10);near(f.diagnostics.saltDissolved,Math.min(.24,f.liquid*MAX_WT/(1-MAX_WT)),1e-10);
 const bad=structuredClone(v7);bad.chapters.unshift({...v7.chapters[0],engine:'climate-v6',id:'legacy'});bad.chapters[1].fromDay=7;assert.throws(()=>createWorld(bad));
 const altered=structuredClone(v7);altered.historyRevision='resolved-genesis-v1';assert.throws(()=>createWorld(altered));
});
test('effective solubility, finite inventory and pressure guards work on V7 without low-pressure phantom melting',()=>{
 const old={ice:24,liquid:0,vapor:0,groundTempC:-22};const args={siteId:'hellas',localTempC:8,pressureMbar:0,liquidus:'bodnar-1993'};
 const s=stepHydrology(old,args,{vaporExchangeFraction:0});assert.equal(s.state.liquid,0);assert.equal(s.state.ice,24);assert.equal(s.diagnostics.saltDissolved,0);
 const d=diagnoseHydrology({ice:1,liquid:.1,vapor:0,groundTempC:-21.2},{...args,pressureMbar:100});
 near(d.saltDissolved,.1*MAX_WT/(1-MAX_WT),1e-12);assert.equal(d.meltPointC,-21.2);assert.throws(()=>stepHydrology(old,{...args,liquidus:'unsupported'}));
});
test('coupled 365-day replay conserves energy and salt; shifts regional triggers, not climate sources',()=>{
 const r=audit(365),h=r.events.VII[1],v=r.events.VII[0];assert.equal(h.oneMgOutside.fullFrame,70);near(h.oneMgOutside.age,69.94315156,1e-6);
 assert.equal(h.twoAndHalfPercent.fullFrame,75);assert.equal(v.oneMgOutside.fullFrame,89);assert.equal(r.events.VI[1].oneMgOutside.fullFrame,65);
 assert(r.max.pO2differenceMbar>0&&r.max.pO2differenceMbar<.00003);assert(r.max.TdifferenceK<1e-6);
});
