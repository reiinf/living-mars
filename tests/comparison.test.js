import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {DAY,createWorld} from '../src/world.js';
import {ESTIMATE_AVAILABLE_FROM} from '../src/laboratory.js';
import {compareObservations,compareInstant,compareNumber} from '../src/comparison.js';
const w=createWorld(JSON.parse(fs.readFileSync(new URL('./pre-energy-world.json',import.meta.url))));
const compare=(a,b,i)=>compareObservations(w.sample(a),a,w.sample(b),b,i);
const intro=ESTIMATE_AVAILABLE_FROM,v5=w.epoch+DAY;
const field=(rows,id)=>rows.find(x=>x.id===id);
test('A/B compare the immutable actual snapshots; changes are B minus A with clear units',()=>{
 const a=w.epoch+123.4,b=intro+5000,sa=w.sample(a),sb=w.sample(b),before=structuredClone([sa,sb]);
 const c=compareObservations(sa,a,sb,b),reverse=compareObservations(sb,b,sa,a);
 assert.deepEqual([sa,sb],before);assert.equal(c.elapsedMs,b-a);assert.equal(c.msA,a);assert.equal(c.msB,b);
 assert.equal(field(c.core,'temp').delta,sb.temp-sa.temp);
 assert.equal(field(c.core,'pressure').delta,sb.pressure-sa.pressure);
 assert.equal(field(c.core,'oxygen-partial').delta,sb.oxygenMbar-sa.oxygenMbar);
 assert.equal(field(c.core,'oxygen-share').delta,sb.oxygenPct-sa.oxygenPct);
 assert.equal(field(c.core,'oxygen-share').deltaUnit,'п.п.');assert.equal(field(c.core,'gas').deltaUnit,'мбар-экв.');
 for(const x of c.core){const y=field(reverse.core,x.id);assert.equal(x.a.n,y.b.n);assert.equal(x.b.n,y.a.n);if(x.delta!==null)assert(Math.abs(x.delta+y.delta)<1e-12);}
 assert.equal(reverse.elapsedMs,-c.elapsedMs);
});
test('composition availability follows exact introduction and V timestamps on each side independently',()=>{
 const a=compare(intro-1,intro);assert.equal(a.airA,'неразделённая проба');assert.equal(a.airB,'начальная оценка');
 for(const x of a.gas){assert.equal(x.a.n,null);assert.equal(x.b.source,'estimate');assert.equal(x.delta,null);assert.equal(x.status,'unknown');}
 const both=compare(intro,intro+5000);for(const x of both.gas){assert.equal(x.status,'estimated');assert.equal(x.delta,x.b.n-x.a.n);}
 const mixed=compare(v5-1,v5);for(const x of mixed.gas){assert.equal(x.a.source,'estimate');assert.equal(x.b.source,'model');assert.equal(x.delta,null);assert.equal(x.status,'incomparable');}
 assert.equal(field(mixed.core,'oxygen-partial').status,'comparable');assert.equal(field(mixed.core,'oxygen-share').status,'comparable');
 for(const id of ['wet','life']){assert.equal(field(mixed.core,id).status,'incomparable');assert.equal(field(mixed.core,id).delta,null);}
 const physical=compare(v5,v5+DAY/2);for(const x of physical.gas){assert.equal(x.status,'comparable');assert.equal(x.delta,x.b.n-x.a.n);}
});
test('water masses distinguish scenario assumptions, absent phases and genuine ledger values; regional choice is independent',()=>{
 const prior=compare(intro-1,intro,1);assert.equal(field(prior.water,'ice').a.n,null);assert.equal(field(prior.water,'ice').b.source,'assumption');
 const estimate=compare(intro,intro+1000,1);assert.equal(field(estimate.water,'ice').a.n,24);assert.equal(field(estimate.water,'ice').delta,null);assert.equal(field(estimate.water,'salt').status,'incomparable');assert.equal(field(estimate.water,'liquid').status,'unknown');assert.equal(field(estimate.water,'pressure').status,'estimated');
 const across=compare(v5-1,v5,1);assert.equal(field(across.water,'ice').status,'incomparable');assert.equal(field(across.water,'vapor').status,'unknown');assert.equal(field(across.water,'pressure').status,'incomparable');
 const physical=compare(v5,v5+DAY/2,1);for(const x of physical.water){assert.equal(x.status,'comparable');assert.equal(x.delta,x.b.n-x.a.n);}
 const other=compare(v5,v5+DAY/2,2);assert.notEqual(field(physical.water,'ice').a.n,field(other.water,'ice').a.n);assert.deepEqual(physical.core,other.core);assert.deepEqual(physical.gas,other.gas);
});
test('bounded observer cursor never samples future, including clock regression and invalid input',()=>{
 assert.equal(compareInstant(w.epoch-100,w.epoch,intro),w.epoch);assert.equal(compareInstant(intro+123,w.epoch,intro),intro);
 assert.equal(compareInstant(intro,w.epoch,w.epoch+10),w.epoch+10);assert.equal(compareInstant(NaN,w.epoch,intro),w.epoch);
 assert.equal(compareInstant(w.epoch+DAY,w.epoch,NaN),w.epoch);
 assert.equal(compareInstant(w.epoch+123.456,w.epoch,intro),w.epoch+123.456);
 assert.equal(compareNumber(null),'—');assert.equal(compareNumber(-0,true),'0');assert.match(compareNumber(1e-7,true),/^\+1,000×10⁻⁷$/);assert.match(compareNumber(-1e-7,true),/^−/);
});
