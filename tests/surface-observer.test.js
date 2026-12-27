import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createWorld,DAY,SITES} from '../src/world.js';
import {createWorld as frozenWorld} from '../docs/research/Q-07/living-mars/src/world.js';
import {readSurface,patchGeometry,createSurfaceHistory,chartGeometry,crossings,TRACE_KG} from '../src/surface-observer.js';

const spec=JSON.parse(fs.readFileSync(new URL('../docs/research/frozen-v7/data/world.json',import.meta.url))),world=createWorld(spec);
const E=world.epoch,ms=d=>E+d*DAY,frame=d=>world.sample(ms(d));
const read=(a,i=1)=>readSurface(frame(a).hydrology.sites[i],SITES[i].id);
const history=createSurfaceHistory(world),win=(d,i=1,span=30)=>history(ms(d),frame(d),i,span);
const near=(x,y,tol=1e-8)=>assert.ok(Math.abs(x-y)<=tol,`${x} not close to ${y}`);

test('start is dry rather than missing; all sites are independent',()=>{
  for(const [i,p] of [1,2.2,.5].entries()){const r=read(0,i);assert.equal(r.state,'dry');assert.equal(r.limit,p);assert.equal(r.areaCm2,0);}
  assert.equal(readSurface(null,'hellas'),null);assert.equal(readSurface(frame(50).hydrology.sites[1],'unmapped'),null);
});
test('use snapshot stocks, not the next full-day processing budget or the advance/event list',()=>{
  const col=frame(70.25).hydrology.sites[1];
  const d=new Proxy(col.diagnostics,{get(target,key){if(!['poreRetainedKgM2','exposedLiquidKgM2','coverage'].includes(key))throw Error('wrong diagnostic');return target[key];}});
  const safe=new Proxy({liquid:col.liquid,diagnostics:d},{get(o,k){if(!(k in o))throw Error('future full step');return o[k];}});
  assert.equal(readSurface(safe,'hellas').state,'open');
  const corrupt={...col,diagnostics:{...col.diagnostics,coverage:.9}};assert.equal(readSurface(corrupt,'hellas'),null);
});
test('VII: pore phase, trace, open threshold and completed daily journal are not conflated',()=>{
  assert.equal(spec.chapters[0].engine,'climate-v7');assert.equal(spec.historyRevision,'nacl-genesis-v1');
  assert.equal(read(43).state,'dry');assert.equal(read(57.1163385).state,'pore');assert.equal(read(64.5).outside,0);
  assert.equal(read(65).state,'pore');near(read(65).pore,1.70316463581);assert.equal(read(69.943).outside,0);
  const a=read(70.25);near(a.outside,.030717953213);near(a.areaCm2,17.065529563);near(a.pore,2.2);assert.equal(frame(70.25).stage,0);
  near(read(70).areaCm2,3.238301138);assert.equal(read(70,0).outside,0);assert.equal(read(70,2).state,'dry');
  near(read(74.96).coverage,.0249832388988);assert.equal(frame(74.96).stage,0);
  assert.ok(read(74.97).areaCm2>=250);assert.equal(frame(74.97).stage,1);
  assert.ok(!frame(74.97).notes.some(n=>n.key==='wet-1'));assert.ok(frame(75).notes.some(n=>n.key==='wet-1'));
});
test('frozen VI control: independent observer calculation and early trace not copied into VII',()=>{
  const pastSpec=JSON.parse(fs.readFileSync(new URL('../docs/research/Q-07/living-mars/data/world.json',import.meta.url)));
  assert.equal(pastSpec.chapters[0].engine,'climate-v6');
  const old=frozenWorld(pastSpec),r=d=>readSurface(old.sample(ms(d)).hydrology.sites[1],'hellas');
  assert.equal(old.epoch,E);assert.equal(r(64.5).outside,0);near(r(64.742).outside,.0293358875);near(r(64.742).areaCm2,16.29771528);
  near(r(65).areaCm2,36.91980918);assert.equal(read(64.742).areaCm2,0);assert.ok(r(67.49).areaCm2>=250);assert.equal(read(67.49).areaCm2,0);
  const h=createSurfaceHistory(old),end=ms(65),t=crossings(h(end,old.sample(end),1,30));
  assert.ok(t<ms(65)&&t>ms(64.537)&&t<ms(64.539));assert.ok(readSurface(old.sample(t).hydrology.sites[1],'hellas').outside>=TRACE_KG);
  assert.ok(readSurface(old.sample(t-1).hydrology.sites[1],'hellas').outside<TRACE_KG);
  assert.equal(crossings(win(65)),null);assert.ok(frame(65).notes.every(n=>n.key!=='wet-1'));
});
test('drawing areas, not radii or invented puddles; clipping labelled by scale, no minimum',()=>{
  for(const a of [0,1e-12,.01,1,16.3,36.9,100,250,10000]){
    const p=patchGeometry(a);near(p.side**2,a);near(2*p.offset+p.side,100);
    const l=patchGeometry(a,10);assert.equal(l.clipped,a>100);near(l.side,Math.min(100,p.side*10));
  }
  for(const bad of [-1,NaN,Infinity,10001])assert.equal(patchGeometry(bad),null);
  assert.equal(patchGeometry(10,0),null);
});
test('one known moment at genesis; a full window contains just past daily knots and selected endpoint',()=>{
  assert.equal(win(0).rows.length,1);const w=win(64.742,1,7);assert.equal(w.start,ms(57.742));assert.equal(w.end,ms(64.742));
  assert.deepEqual(w.rows.slice(1,-1).map(r=>(r.ms-E)/DAY),[58,59,60,61,62,63,64]);
  near(w.rows.at(-1).reading.liquid,read(64.742).liquid);
});
test('no sample beyond selected frame, even when rewinding a future-populated cache; no full frame retained',()=>{
  let end=0;const calls=[];const guarded={epoch:E,sample(t){assert.ok(t<=end,'lookahead');calls.push(t);return world.sample(t);}};
  const make=createSurfaceHistory(guarded);
  for(const d of [70.25,43.25,0,69.943,70.25,33.2]){
    end=ms(d);const f=frame(d),w=make(end,f,1,30);
    assert.ok(w.rows.every(r=>r.ms<=end));assert.equal(w.rows.at(-1).ms,end);
    assert.ok(w.rows.every(r=>!('flows' in r.reading)));
    if(d===69.943)assert.equal(crossings(w),null);
  }
  assert.ok(calls.length>0);
});
test('a late live frame paired with an earlier selected instant cannot appear at the end of the chart',()=>{
  const past=ms(69.943),late=frame(70.25),reads=[];
  const h=createSurfaceHistory({epoch:E,sample(t){assert.ok(t<=past);reads.push(t);return world.sample(t);}});
  const w=h(past,late,1,7);assert.equal(w.rows.at(-1).reading.outside,0);assert.equal(crossings(w),null);assert.ok(reads.includes(past));
});
test('cache shared for all sites, finite history work per paint; no world mutations across many visits',()=>{
  const c=[];const h=createSurfaceHistory({epoch:E,sample(t){c.push(t);return world.sample(t);}});
  const f=frame(70.25),copy=structuredClone(f);h(ms(70.25),f,1,30);assert.ok(c.length<=31);
  c.length=0;h(ms(70.25),f,2,30);assert.ok(c.length<=1);assert.deepEqual(f,copy);assert.deepEqual(frame(70.25),copy);
  assert.throws(()=>h(ms(70.25),f,5,7));assert.throws(()=>h(ms(70.25),f,1,365));
});
test('navigate to the first rising 1 mg in visible period, within 1 ms; not a new physics threshold',()=>{
  const w=win(70),t=crossings(w);assert.equal(t,1804262193241);assert.ok(t<ms(70)&&t>ms(69.943));
  const readMs=t=>readSurface(world.sample(t).hydrology.sites[1],'hellas').outside;
  assert.ok(readMs(t)>=TRACE_KG);assert.ok(readMs(t-1)<TRACE_KG);
  assert.equal(crossings(history(t-1,world.sample(t-1),1,30)),null);
  assert.equal(crossings(history(t,world.sample(t),1,30)),t);
  assert.equal(crossings(win(200,1,7)),null);
});
test('graph does not make positive area before pore capacity and uses same time for selected point',()=>{
  let w=win(69.943),g=chartGeometry(w);assert.equal(g.fill,'');assert.equal(g.endX,346);assert.ok(!/NaN|Infinity/.test(g.line));w=win(70);
  g=chartGeometry(w);assert.ok(g.fill.endsWith('Z'));assert.ok(g.endY<g.thresholdY);
  assert.equal(chartGeometry(win(0)).endX,38);assert.equal(chartGeometry(win(70,2)).fill,'');
});
test('missing records split lines and do not invent a threshold crossing; rising then falling creates a closed band',()=>{
  const mk=(arr)=>({start:0,end:arr.length-1,limit:2,rows:arr.map((liq,i)=>({ms:i,reading:liq===null?null:{liquid:liq}}))});
  let s=mk([1,null,3,1]);assert.equal(crossings(s),null);
  let g=chartGeometry(s);assert.equal(g.line.match(/M/g).length,2);assert.equal(g.fill.match(/Z/g).length,1);
  g=chartGeometry(mk([1,3,1,3,1]));assert.equal(g.fill.match(/Z/g).length,2);
  assert.equal(chartGeometry(mk([1,null])).endY,null);
});
