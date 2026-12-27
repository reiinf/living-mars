import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createWorld,SITES,DAY} from '../src/world.js';
import {groundSection as ledger,amplitudeAtDepth as amplitude,massLabel} from '../src/ground-section.js';
const w=createWorld(JSON.parse(fs.readFileSync(new URL('../docs/research/frozen-v7/data/world.json',import.meta.url))));
const at=(age,i)=>w.sample(w.epoch+age*DAY).hydrology.sites[i];
const obs=(age,i)=>ledger(at(age,i),SITES[i].id);
function near(a,b,tol=1e-8){assert.ok(Math.abs(a-b)<tol,`${a} vs ${b}`);}
test('ground section: all genesis stocks traceable without pretending phase depths',()=>{
 assert.deepEqual(SITES.map((s,i)=>[obs(0,i).ice,obs(0,i).state,obs(0,i).vapor]),[[8,'ice',0],[24,'ice',0],[2,'ice',0]]);
 assert.equal(ledger(null,'hellas'),null);assert.equal(ledger(at(0,0),'unmeasured'),null);
});
test('ground section: exact 18:00 MSK inventory on day 58; no invented open water',()=>{
 const age=(Date.parse('2026-12-27T15:00:00Z')-w.epoch)/DAY*30,sections=SITES.map((s,i)=>obs(age,i));
 assert.deepEqual(sections.map(s=>s.state),['pore','pore','ice-vapor']);near(sections[0].inside,.5751211905);near(sections[1].inside,1.144118701);
 for(let i=0;i<sections.length;i++){const s=sections[i];near(s.total,[8,24,2][i]);assert.equal(s.outside,0);near(s.inside+s.leftToThreshold,s.limit);}
 near(sections[1].poreEquivalentMm,sections[1].inside/.4);
});
test('ground section: fractional readout not forward daily flows',()=>{
 const at43=at(43,1);assert.ok(at43.flows.melt>0);assert.equal(ledger(at43,'hellas').state,'ice-vapor');
 const pre=obs(65,1);assert.equal(pre.outside,0);
 const half=obs(69.5,1),next=obs(70,1);
 assert.equal(half.state,'pore');assert.equal(half.outside,0);assert.ok(half.leftToThreshold>0);assert.equal(next.state,'open');near(next.outside,.00582894205);
 assert.equal(next.inside,next.limit);assert.equal(next.leftToThreshold,0);
});
test('ground section: rejects bad stocks or inconsistent partition; never mutates snapshot or reads endpoint rates',()=>{
 const c=structuredClone(at(65,1)),original=structuredClone(c);ledger(c,'hellas');assert.deepEqual(c,original);
 const bogus={...c,flows:{melt:1e9},diagnostics:{...c.diagnostics}};assert.deepEqual(ledger(bogus,'hellas'),ledger(c,'hellas'));
 assert.equal(ledger({...c,ice:-1},'hellas'),null);assert.equal(ledger({...c,diagnostics:{...c.diagnostics,poreRetainedKgM2:0}},'hellas'),null);
 assert.equal(ledger({...c,groundTempC:NaN},'hellas'),null);
});
test('InSight heat diagnostic: analytical boundary, calibrated contrast at 10cm, monotonicity and range',()=>{
 assert.deepEqual(amplitude(0),{diurnal:1,annual:1});near(amplitude(10).diurnal,.049748536939);near(amplitude(10).annual,.886254124154);
 for(let i=1;i<=30;i++)for(const name of ['diurnal','annual'])assert.ok(amplitude(i)[name]<amplitude(i-1)[name]);
 for(const x of [-1,30.0001,NaN,null])assert.throws(()=>amplitude(x),RangeError);
});
test('ground section: unknown, zero and sub-milligram amounts are distinct',()=>{
 assert.equal(massLabel(NaN),'—');assert.equal(massLabel(-.1),'—');assert.equal(massLabel(0),'0 г');assert.equal(massLabel(1e-10),'< 1 мг');
 assert.equal(massLabel(.00004),'40 мг');assert.equal(massLabel(.00437),'4,37 г');assert.equal(massLabel(1.36454),'1,36 кг');
});

test('frozen VI control: use the same intact ground observer and keep the original day-57 and day-65 regression',()=>{
 const vi=createWorld(JSON.parse(fs.readFileSync(new URL('../docs/research/Q-08/v6-world.json',import.meta.url))));
 const vals=age=>vi.sample(vi.epoch+age*DAY).hydrology.sites.map((v,i)=>ledger(v,SITES[i].id));
 const age=(Date.parse('2026-12-27T15:00:00Z')-vi.epoch)/DAY*30,prev=vals(age),open=vals(65)[1];
 near(prev[0].inside,.688443566);near(prev[1].inside,1.364541692);assert.equal(vals(64.5)[1].outside,0);near(open.outside,.06645565652);assert.equal(open.inside,open.limit);
});
