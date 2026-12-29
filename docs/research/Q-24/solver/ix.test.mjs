import test from 'node:test';import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';import {fileURLToPath} from 'node:url';import {resolve} from 'node:path';import {createHash} from 'node:crypto';
import {warmConstants} from './empirical.mjs';import {ixModel} from './ix.mjs';import {warmProbe,coldHull,finiteWindow,SNAPSHOT} from './run.mjs';import {uptakeFraction,solve} from './finite-carbon.mjs';import {holdouts} from './holdouts.mjs';
const root=process.env.MARS_Q24_ROOT||fileURLToPath(new URL('../../../../',import.meta.url));
const w=await ixModel(root),eq=(a,b,t=2e-11)=>assert(Math.abs(a-b)<=t*Math.max(1,Math.abs(a),Math.abs(b)),a+' != '+b);
test('core inputs and import graph byte-identical to documented IX SHA (independent of checkout metadata)',async()=>{
 const raw=await readFile(new URL('./baseline-blobs.json',import.meta.url),'utf8'), files=JSON.parse(raw);
 for(const [name,id] of Object.entries(files)){const bytes=await readFile(resolve(root,name));const h=createHash('sha1');h.update('blob '+bytes.length+'\0');h.update(bytes);assert.equal(h.digest('hex'),id,name);}
});
test('IX native composition and solvent units; dry Olympus, cold Hellas, warm Valles; immutable sampling',()=>{
 const s=w.sample(SNAPSHOT);assert.deepEqual(s,w.sample(SNAPSHOT));assert.equal(s.length,3);
 assert.equal(new Date(w.observedUTC(SNAPSHOT)).toISOString(),'2026-12-29T02:21:02.119Z');
 const [v,h,o]=s;assert.equal(v.site,'valles');assert.equal(h.site,'hellas');assert.equal(o.site,'olympus');
 eq(v.packet.waterKg,7.969663531258222);eq(v.initialPco2Atm*1013.25,109.288704,.00000002);
 assert.equal(warmProbe(h),null);assert.equal(warmProbe(o),null);
 assert.equal(warmProbe(s[0],{wetShare:0}).summary.aqMol,0);
 for(const x of s){eq(x.packet.gasCO2Mol+x.packet.nonCO2DryMol,x.dryMoles);if(x.packet.waterKg>0){eq(1000*x.packet.dissolvedSaltKg/(x.packet.dissolvedSaltKg+x.packet.waterKg),x.saltGkgSolution);}}
 const rp=solve({...v.packet,gasCO2Mol:v.packet.gasCO2Mol-.1,liquidCarbonMol:.1},warmConstants(v.groundC,v.saltMolal));
 eq(rp.aqMol,warmProbe(v).r.aqMol);assert(Math.abs(rp.aqMol-.1+0.040819)<2e-6);
 const f=warmProbe(v,{gasShare:1}),small=warmProbe(v,{gasShare:.001});
 assert(f.summary.fractionOfStartingPacketCO2<.002&&small.summary.fractionOfStartingPacketCO2>.88);
 assert(warmProbe(v,{m:0}).summary.aqMol>f.summary.aqMol);assert(warmProbe(v,{A:.005}).summary.pHm>f.summary.pHm+1.8);
 assert.deepEqual(s,w.sample(SNAPSHOT));
});
test('native rigid control: vapour partial stays fixed, volume fixed; piston partial changes and total P fixed',()=>{
 for(const z of w.sample(103).slice(0,2)){const rigid=warmProbe(z,{law:'rigid'}),pist=warmProbe(z);
   eq(rigid.summary.vapourPartialChangeMbar,0);eq(rigid.r.volumeRatio,1);assert(rigid.r.finalTotalPressureAtm<z.packet.pressureAtm);
   assert(pist.summary.vapourPartialChangeMbar>0);eq(pist.r.finalTotalPressureAtm,z.packet.pressureAtm);assert(pist.r.volumeRatio<1);}
});
test('cold convex hull rejects intentionally impossible high-cold low-salt pair and respects all 7 measured vertices',()=>{
 for(const [t,s] of [[-1,34.9],[-1,108.8],[-1,151.9],[-2,108.8],[-2,151.9],[-5,151.9],[-10,151.9]])assert(coldHull(t,s));
 for(const [t,s] of [[-10,35],[-9,40],[-2,32],[1,150],[-10,153]])assert.equal(coldHull(t,s),false);
});
test('rate control, no additional carbon by replay, and semigroup under constant conditions',()=>{
 const row=w.sample(103)[0],r=Array.from({length:11},(_,i)=>({...row,age:103+i}));
 const x=finiteWindow(r,0),y=finiteWindow(r,Infinity),z=finiteWindow(r,.04);
 eq(x.terminalAqMol,0);assert(y.terminalAqMol>0);eq(y.terminalAqMol,z.terminalAqMol/uptakeFraction(.04*r.length));
 eq(y.terminalAqMol,y.grossUptakeMol-y.grossOutgasMol);eq(y.terminalGasMol+y.terminalAqMol,y.startCMol);
 assert(y.invalidSumOfIndependentSnapshotsMol>10*y.terminalAqMol);
});
test('no tuning on independent He–Morse observations: warm pure-water-coefficient comparison',()=>{
 const r=holdouts();assert.equal(r.rows.length,12);assert.equal(r.partial039atm.n,4);
 assert(r.all.mapePct>5&&r.all.mapePct<7);assert(r.all.maxAbsPct>15);assert(r.all.pureWaterMapePct>35);assert(r.partial039atm.mapePct<5);
});
