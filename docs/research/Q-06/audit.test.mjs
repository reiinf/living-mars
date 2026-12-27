import test from 'node:test';
import assert from 'node:assert/strict';
import {auditWaterKg,auditEnergyJ,auditMoles,simulateFixed,replayCheck,convergence} from './audit.mjs';
test('finite water transfer tracks dry vapor trap and detects unspent/missing/wrong-source kg',()=>{
 const a={ice:8,water:0,vapor:0,trap:0},b={ice:7.8,water:.1,vapor:.05,trap:.05};
 const f=[{from:'ice',to:'water',kg:.1},{from:'ice',to:'vapor',kg:.1},{from:'vapor',to:'trap',kg:.05}];
 assert(Math.abs(auditWaterKg(a,b,f,{ordered:true}).totalKg-8)<1e-12);
 assert.throws(()=>auditWaterKg(a,b,f.slice(0,2)));
 assert.throws(()=>auditWaterKg(a,{...b,trap:.15},f));
 assert.throws(()=>auditWaterKg(a,b,[...f,{from:'outside',to:'trap',kg:1}]));
 assert.throws(()=>auditWaterKg(a,b,[{from:'vapor',to:'trap',kg:.05},...f.slice(0,2)],{ordered:true}));
});
test('absolute whole-domain energy balances internal conductive transfer once and refuses undeclared/unknown energy',()=>{
 const a={surface:-20e6,buried:-40e6,finiteSource:500},b={surface:-20e6+700,buried:-40e6+300,finiteSource:0};
 const l={internal:[{from:'finiteSource',to:'surface',J:500},{from:'surface',to:'buried',J:300}],boundary:[{channel:'light',store:'surface',inJ:1500,outJ:1000}]};
 assert.equal(auditEnergyJ(a,b,l,{allowedBoundary:['light'],nonnegativeStores:['finiteSource']}).inJ,1500);
 assert.throws(()=>auditEnergyJ(a,b,l));assert.throws(()=>auditEnergyJ(a,b,{...l,boundary:null}));
 assert.throws(()=>auditEnergyJ(a,{...b,finiteSource:500},l,{allowedBoundary:['light']}));
 assert.throws(()=>auditEnergyJ(a,b,{...l,internal:[...l.internal,{from:'surface',to:'buried',J:300}]},{allowedBoundary:['light']}));
 assert.throws(()=>auditEnergyJ(a,b,{...l,boundary:[{channel:'light',store:'surface',inJ:1500,outJ:NaN}]},{allowedBoundary:['light']}));
});
test('independent Fe(II)-silicate reaction checks all atoms and charge, never invents acid/water',()=>{
 const F={rock:{atoms:{Fe:2,Si:1,O:4},charge:0},acid:{atoms:{H:1},charge:1},iron:{atoms:{Fe:1},charge:2},silicic:{atoms:{H:4,Si:1,O:4},charge:0}};
 const before={rock:1,acid:4,iron:0,silicic:0},after={rock:.5,acid:2,iron:1,silicic:.5};
 const r={id:'finite acid dissolution',stoich:{rock:-1,acid:-4,iron:2,silicic:1},extentMol:.5};
 assert.equal(auditMoles(before,after,F,[r]).atomsMol.Fe,2);
 assert.throws(()=>auditMoles(before,after,F,[{...r,stoich:{...r.stoich,acid:-3}}]));
 assert.throws(()=>auditMoles(before,{...after,acid:4},F,[r]));
 assert.throws(()=>auditMoles(before,{...after,newStuff:1},F,[r]));
});
test('fixed-grid exact replay and refinement rejects hidden daily stepping, unknown data or time travel',()=>{
 const setup={initial:{x:1},untilSeconds:64,dtSeconds:8,forcingAt:t=>({f:t/100}),advance:(s,{dtSeconds,t0Seconds,forcingAt})=>({state:{x:s.x+dtSeconds*forcingAt(t0Seconds).f},ledger:{dtSeconds}})};
 const v=replayCheck(setup,32);assert.equal(v.x,18.92);
 assert.throws(()=>simulateFixed({...setup,untilSeconds:63}));
 assert.throws(()=>simulateFixed({...setup,advance:(s,{t0Seconds,forcingAt})=>{forcingAt(t0Seconds+9);return {state:s,ledger:{}};}}));
 assert.throws(()=>simulateFixed({...setup,advance:s=>{s.x++;return {state:s,ledger:{}};}}));
 const a=[8,4,2].map(dtSeconds=>simulateFixed({...setup,dtSeconds}));
 assert(convergence(a,[{id:'x',read:s=>s.x,absolute:.7,relative:0}]).pass);
 assert(!convergence(a,[{id:'x',read:s=>s.x,absolute:.1,relative:0}]).pass);
});
