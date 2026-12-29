// Physical revision, not a calendar event: same initial Mars and finite reservoirs.
import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import {createHash} from 'node:crypto';
import {createWorld,DAY} from '../src/world.js';
import {createWorld as frozenWorld} from '../docs/research/frozen-v7/src/world.js';
import {narrowCO2Target as f,CO2_TARGET_REFERENCE_MBAR as p0} from '../src/co2-response.js';
const get=p=>fs.readFileSync(new URL('../'+p,import.meta.url)),json=p=>JSON.parse(get(p)),old=json('docs/research/frozen-v7/data/world.json'),now=json('docs/research/frozen-v8/data/world.json'),sha=b=>createHash('sha256').update(b).digest('hex'),frozen='docs/research/frozen-v7/';
const near=(a,b,e=1e-10)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<e,a+' != '+b),at=(w,d)=>w.sample(w.epoch+d*DAY);
test('kernel VII is byte-pinned, not a label for regenerated old outputs',()=>{
 const pins=json(frozen+'sha256.json');for(const [file,h] of Object.entries(pins))assert.equal(sha(get(frozen+file)),h,file);
 const original=json('docs/research/Q-09/redox/forcing.json');assert.equal(pins['data/world.json'],original.worldSHA256);
 for(const [file,h] of Object.entries(original.sourceSHA256)) assert.equal(pins[file],h,file);
 assert.equal(sha(get(frozen+'data/world.json')),'fb088a9ba2aa981c5ca3d2aa80f9f9c66141cd9dcbfd46d36f87fe9e92c81361');assert.equal(sha(get('data/observation-clock.json')),pins['data/observation-clock.json']);
 const a=createWorld(old),b=frozenWorld(old);for(const d of [0,.5,20,67.1,277,1000])assert.deepEqual(at(a,d),at(b,d));
});
test('VIII uses one named history, shared seed/impulse/stores and does not back-switch',()=>{
 assert.equal(now.historyRevision,'co2-dry-reference-genesis-v1');assert.equal(now.chapters.length,1);assert.equal(now.chapters[0].engine,'climate-v8');assert.equal(now.chapters[0].fromDay,0);
 for(const key of ['worldId','seed','epoch','schema','genesis','geology'])assert.deepEqual(now[key],old[key]);
 for(const k of ['heat','volatiles'])assert.equal(now.chapters[0][k],old.chapters[0][k]);
 const a=at(createWorld(old),0),b=at(createWorld(now),0);assert.deepEqual(a.atmosphere.state,b.atmosphere.state);assert.deepEqual(a.geology,b.geology);
 assert.deepEqual(b.hydrology.sites.map(h=>h.ice),[8,24,2]);assert.equal(a.pressure,b.pressure);assert.equal(a.temp,b.temp);
 for(const fake of [{...now,historyRevision:undefined},{...now,historyRevision:old.historyRevision},{...now,chapters:[now.chapters[0],{...now.chapters[0],id:'copy',fromDay:30}]}])assert.throws(()=>createWorld(fake));
});
test('Pa/mbar and calibrated anomaly at 50 mbar; both joins continuous with no extrapolation of dry fit',()=>{
 near(f(p0),0);near(f(50),4.361132205265534);near(f(100),6.86165,.00002);near(f(105)-f(100),.017*5);near(f(5)-f(6),-.017);near(f(100+1e-7),f(100-1e-7),1e-7);near(f(6+1e-7),f(6-1e-7),1e-7);
 for(const p of [-1,NaN,Infinity])assert.throws(()=>f(p));
});
test('global conditional sink has no site-area input or extra source; exact finite thermal exhaustion kept',()=>{
 const a=createWorld(now),b=createWorld(old);
 for(const d of [0,1,44,67.0982829861,277,1000,1584,1585,2748]){
 const x=at(a,d),y=at(b,d);assert.equal(x.daily.engine,'climate-v8');assert.equal(x.geology.heat,y.geology.heat);assert.equal(x.atmosphere.state.deep.o2,0);assert.equal(x.atmosphere.state.escaped.o2,0);assert.ok(x.atmosphere.state.bound.o2<=.02+1e-12);assert.equal(x.living,0);}
 assert(at(a,1584).geology.heat>0);assert.equal(at(a,1585).geology.heat,0);near(at(a,2748).temp,-54.8458644686,1e-8);
 const earlier=at(a,67.0982829861);near(earlier.temp,-26.3465330794,1e-8);near(earlier.hydrology.sites[1].liquid,2.28763016031,1e-9);
});
