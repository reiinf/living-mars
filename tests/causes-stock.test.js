import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {causeView,signed} from '../src/causes.js';
const spec=JSON.parse(fs.readFileSync(new URL('../data/world.json',import.meta.url)));
const dom=()=>{const nodes=new Map();return {getElementById(id){if(!nodes.has(id))nodes.set(id,{textContent:'',dataset:{},parentElement:{dataset:{}},setAttribute(){}});return nodes.get(id);}}};
const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
test('IX cause cards distinguish actual stock at genesis and selected snapshot from full-step rate',()=>{
 const w=createWorld(spec), d=dom(), el=id=>d.getElementById(id);
 const opening=w.sample(w.epoch), later=w.sample(w.epoch+166.40418576388888*DAY);
 assert(later.pressure>opening.pressure); assert(later.daily.pressure<opening.daily.pressure);
 assert(later.temp>opening.temp); assert(later.daily.temperature<opening.daily.temperature);
 assert(later.oxygenPct<opening.oxygenPct);
 for (const s of [opening,later]) {
   const copy=structuredClone(s);
   for(const i of [0,1,2]){
    causeView(s,i,d);
    assert.equal(el('pressure-current').textContent,fmt(s.pressure,2)+' мбар');
    assert.equal(el('temperature-current').textContent,fmt(s.temp,1)+' °C');
    assert.equal(el('oxygen-current').textContent,fmt(s.oxygenPct*10000,2));
    assert.equal(el('rate-pressure').textContent,signed(s.daily.pressure));
    assert.equal(el('rate-temp').textContent,signed(s.daily.temperature));
    assert.equal(el('rate-oxygen').textContent,signed(s.daily.oxygenMbar,7));
    const col=s.hydrology.sites[i];
    assert.match(el('water-current').textContent,new RegExp(fmt(100*col.coverage,2)+'%'));
    assert(el('water-phases-current').textContent.includes('в порах: '+fmt(col.diagnostics.poreRetainedKgM2,4)));
    assert(el('water-phases-current').textContent.includes('вне пор: '+fmt(col.diagnostics.exposedLiquidKgM2,4)));
    assert.equal(el('gate-warmth').dataset.pass,String(col.readiness.waterPresent));
   }
   assert.deepEqual(s,copy);
 }
 // In Olympus, some solution exists but none is exposed at this moment.
 assert(later.hydrology.sites[2].liquid>0); assert.equal(later.hydrology.sites[2].coverage,0);
 causeView(later,2,d); assert.equal(el('water-current').textContent,'Открытая влажная площадь колонки: 0,00%.');
 assert.equal(el('gate-warmth').dataset.pass,'true');
});
test('actual page keeps water and life separate from the interior and global atmospheric balance',()=>{
 const html=fs.readFileSync(new URL('../index.html',import.meta.url),'utf8');
 const water=html.indexOf('id="subsurface"'),cause=html.indexOf('id="causality"'),journal=html.indexOf('id="journal"');
 assert(water>0&&cause>water&&journal>cause);
 const sub=html.slice(water,cause), global=html.slice(cause,journal);
 for(const id of ['water-cause-card','water-current','water-phases-current','rate-water','flow-water','cause-region']){assert(sub.includes('id="'+id+'"'));assert(!global.includes('id="'+id+'"'))}
 for(const id of ['pressure-current','temperature-current','oxygen-current','rate-pressure','rate-temp','rate-oxygen'])assert(global.includes('id="'+id+'"'));
 assert(global.includes('Давление и температура внутри очага не рассчитаны'));
 assert(global.includes('Чистое изменение за сутки'));
});
