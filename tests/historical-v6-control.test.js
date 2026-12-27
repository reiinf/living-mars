import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import {createHash} from 'node:crypto';
import {createWorld,DAY} from '../src/world.js';import {createWorld as historical} from '../docs/research/Q-07/living-mars/src/world.js';
const at=p=>new URL('../docs/research/Q-07/living-mars/'+p,import.meta.url),read=p=>fs.readFileSync(at(p)),sha=b=>createHash('sha256').update(b).digest('hex');
test('VI physical control: manifest, engine, all local source dependencies, epoch and clock remain frozen, distinct from VII',()=>{
 const bytes=read('source-digests.json'),files=JSON.parse(bytes);assert.equal(sha(bytes),'9bd6c1a1a76352ed7cea33cd32cff1da02f2d28a975e752ab146662a8562390a');assert.equal(Object.keys(files).length,20);
 for(const [p,h] of Object.entries(files)){assert(/^(src\/[a-z-]+\.js|data\/[a-z-]+\.json|package\.json)$/.test(p));assert.equal(sha(read(p)),h,p);}
 assert.equal(sha(read('src/world.js')),'9446875eb28e4717375257c6c247956e56b10115949bc79b960ea41faab581a5');
 assert.equal(sha(read('src/hydrology.js')),'4f9610dd76e197b2e17ba0a276926fe021b20040a573b67bd8290d50dca05929');
 assert.equal(sha(read('data/world.json')),'1cad455b119becc2c87efea0e1c6e6f51398da487bc1db9261bc5f7f8a0de348');
 const old=fs.readFileSync(new URL('../docs/research/Q-08/v6-world.json',import.meta.url)),active=fs.readFileSync(new URL('../data/world.json',import.meta.url)),liveClock=fs.readFileSync(new URL('../data/observation-clock.json',import.meta.url));
 assert.equal(sha(old),files['data/world.json']);assert.notEqual(sha(active),sha(old));assert.equal(sha(liveClock),files['data/observation-clock.json']);
});
test('frozen implementation vs active engine replaying VI: bit-identical diagnostics and journals across early/late, forward/back reads',()=>{
 const spec=JSON.parse(read('data/world.json')),old=historical(spec),current=createWorld(spec);
 for(const age of [0,.001,8,44.88,64.538,65,68,95.3,146,365,1290,1585,68.12,0]){
  const t=old.epoch+age*DAY;assert.deepEqual(current.sample(t),old.sample(t),'VI age '+age);
 }
});
