// Verify disclosure in the actual presentation functions using the production world.
// Browser geometry and keyboard/focus behavior are covered by the browser suites.
import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {renderAtmosphere,renderChemistry,ESTIMATE_AVAILABLE_FROM as E} from '../src/laboratory.js';
import {causeView} from '../src/causes.js';
const spec=JSON.parse(readFileSync(new URL('../data/world.json',import.meta.url)));
const V=Date.parse(spec.epoch)+DAY;
// Deliberately tiny DOM double. Does not interpret CSS or pretend to be a browser.
class Node {
 constructor(){this.childNodes=[];this.style={};this.dataset={};this.attrs={};this.text='';this.parentElement={dataset:{}};}
 get textContent(){return this.text+this.childNodes.map(n=>typeof n==='string'?n:n.textContent).join('');}
 set textContent(t){this.text=String(t);this.childNodes=[];}
 append(...nodes){for(const node of nodes)if(typeof node==='object')node.parentElement=this;this.childNodes.push(...nodes);}
 prepend(...nodes){for(const node of nodes)if(typeof node==='object')node.parentElement=this;this.childNodes.unshift(...nodes);}
 replaceChildren(...nodes){this.text='';this.childNodes=[];this.append(...nodes);}
 setAttribute(k,v){this.attrs[k]=String(v);}
}
function dom(){const nodes=new Map();return {getElementById:id=>{if(!nodes.has(id))nodes.set(id,new Node());return nodes.get(id);},createElement:()=>new Node(),createDocumentFragment:()=>new Node()};}
const table=node=>node.childNodes.slice(1).map(row=>row.childNodes.map(c=>c.textContent));
const valuePairs=node=>Object.fromEntries(node.childNodes.map(r=>r.childNodes.map(c=>c.textContent)));

test('one gas table survives early record, estimate and detailed method; the finite reservoir is always shown',()=>{
 const previous=globalThis.document,doc=dom();globalThis.document=doc;
 try{
  const world=createWorld(spec),el=id=>doc.getElementById(id);
  let headings,nodeBefore;
  for(const ms of [world.epoch,E-1,E,E+1,V-1,V,V+1,V-1,E-1,world.epoch]){
   const state=world.sample(ms),view={ms,day:state.day,mode:'archive'};renderAtmosphere(state,view);
   const rows=table(el('air-composition')),names=rows.map(k=>k[0]);
   if(headings){assert.deepEqual(names,headings);assert.equal(el('air-composition').childNodes[1],nodeBefore);}
   else{headings=names;nodeBefore=el('air-composition').childNodes[1];}
   for(const name of ['CO₂','N₂','Ar','O₂','CO']){
    const row=rows.find(([n])=>n.startsWith(name+' ·'));assert.ok(row);
    if(name==='O₂'){assert.equal(row[1],'0,008268');assert.doesNotMatch(row[2],/≈|—/);}
    else for(const val of row.slice(1)){if(ms<E)assert.equal(val,'—');else if(ms<V)assert.match(val,/^≈/);else assert.doesNotMatch(val,/≈|—/);}
   }
   const pools=valuePairs(el('air-reservoirs'));assert.match(pools['Остаток в недрах'],/мбар-экв/);
   if(ms===world.epoch)assert.match(pools['Остаток в недрах'],/^260 /);
   if(Math.abs(ms-V)<=1)assert.match(pools['Остаток в недрах'],/^258,78 /);
   for(const title of ['Связано в грунте','Ушло в космос']){if(ms<V)assert.equal(pools[title],'—');else if(ms===V)assert.match(pools[title],/^0 /);}
   const budget=el('air-budget').childNodes;
   assert.equal(budget.length,3);assert.equal(budget[0].dataset.sign,'pos');
   for(const b of budget.slice(1))assert.equal(b.dataset.sign,ms<V?'unknown':'neg');
  }
 }finally{if(previous===undefined)delete globalThis.document;else globalThis.document=previous;}
});

test('old O₂ dilution and no separate loss record are distinguishable from measured model zero or a new biological event',()=>{
 const w=createWorld(spec),d=dom(),el=id=>d.getElementById(id);
 for(const region of [0,1,2])for(const ms of [V-1,V,V+1,V-1]){
  const s=w.sample(ms);causeView(s,region,d);const legacy=ms<V;
  assert.equal(el('rate-oxygen').dataset.sign,legacy?'zero':'neg');
  assert.equal(el('rate-oxygen-share').dataset.sign,'neg');assert.equal(el('rate-volatiles').dataset.sign,'pos');
  for(const id of ['rate-pressure-loss','rate-pressure-escape','rate-oxygen-sink','rate-oxygen-escape','rate-oxygen-mixing']){
   assert.equal(el(id).dataset.sign,legacy?'unknown':'neg');if(legacy)assert.equal(el(id).textContent,'—');
  }
  assert.equal(el('gate-pressure').dataset.pass,legacy?'unknown':'true');
  assert.equal(el('gate-warmth').dataset.pass,legacy?'unknown':'false');
  assert.equal(el('gate-life-temp').dataset.pass,legacy?'unknown':'false');
  assert.equal(el('rate-life').dataset.sign,'zero');assert.equal(el('rate-oxygen-source').dataset.sign,legacy?'unknown':'zero');
 }
});

test('showing regional chemical information never promotes elemental carriers or sunlight into availability for life',()=>{
 const previous=globalThis.document,d=dom();globalThis.document=d;
 try{
  const w=createWorld(spec),el=id=>d.getElementById(id);let initialRows;
  for(const i of [0,1,2])for(const ms of [E-1,E,V-1,V,V+1,E-1]){
   const s=w.sample(ms);renderChemistry(s,{ms,mode:'archive',day:s.day},i);
   const rows=table(el('chem-stocks'));assert.equal(rows.length,7);assert(rows.every(r=>/не оценена/i.test(r[1])));
   if(initialRows)assert.deepEqual(rows.map(r=>r[0]),initialRows);else initialRows=rows.map(r=>r[0]);
   const energy=valuePairs(el('chem-energy')),flows=valuePairs(el('chem-flows'));
   assert.equal(energy['Химическая свободная энергия'],'не оценена');assert.equal(energy['В порах грунта'],'—');
   if(ms<V){assert.equal(energy['Падающий поток света'],'—');assert.equal(flows['Жидкая вода'],'—');}
   else{assert.match(energy['Падающий поток света'],/Вт\/м²/);assert.match(flows['Жидкая вода'],/^0 /);}
  }
 }finally{if(previous===undefined)delete globalThis.document;else globalThis.document=previous;}
});
