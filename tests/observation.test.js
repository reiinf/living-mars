import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {DAY,SITES,createWorld} from '../src/world.js';
import {OBSERVATION_FIELDS,POLAR_TARGETS,observation} from '../src/observation.js';
import {sampleRelief,project} from '../src/globe.js';
const source=JSON.parse(fs.readFileSync(new URL('../data/world.json',import.meta.url)));
test('observation layers read the selected historical moment and never invent a global map',()=>{
 const w=createWorld(source),start=w.sample(w.epoch),late=w.sample(w.epoch+90.4*DAY),copy=structuredClone(late);
 assert.equal(SITES.length,3);
 for(let i=0;i<3;i++){
  const t=observation(late,i,'temperature'),water=observation(late,i,'water'),life=observation(late,i,'life');
  assert.equal(t.value,late.daily.regions[i].localTemp);assert.equal(water.value,100*late.sites[i].water);assert.equal(life.value,100*late.sites[i].life);
  assert.equal(observation(start,i,'water').value,0);assert.equal(observation(start,i,'life').tone,'dry');
  for(const field of Object.keys(OBSERVATION_FIELDS))assert(OBSERVATION_FIELDS[field].legend.some(x=>x.tone===observation(late,i,field).tone));
 }
 assert(observation(late,1,'water').value>0);assert.notEqual(observation(late,1,'life').tone,'dry');
 assert.deepEqual(late,copy);assert.throws(()=>observation(late,3,'temperature'));assert.throws(()=>observation(late,1,'made-up'));
 assert.equal(observation(w.sample(w.epoch),1,'water').value,0);
});
test('polar geography is a navigation aid, not a fictional computed ice stock',()=>{
 for(const pole of Object.values(POLAR_TARGETS)){
  assert(Math.abs(pole.lat)>65);assert(!SITES.includes(pole));assert(!('water' in pole));assert(!('ice' in pole));
  const [x,y,z]=project(pole.lat,pole.lon,pole.lat*Math.PI/180,pole.lon*Math.PI/180);assert(Math.abs(x)<1e-10&&Math.abs(y)<1e-10&&Math.abs(z-1)<1e-10);
 }
});
test('bilinear actual relief interpolation works inside a tile and over geographic seams',()=>{
 const tiles=Array.from({length:8},(_,i)=>new Uint8Array(4).fill(20*(i+1))),needed=new Uint8Array(8),T=2,W=8,H=4;
 const local=[...tiles];local[0]=new Uint8Array([0,10,20,30]);
 assert.equal(sampleRelief(local,needed,.5/W,.5/H,T),15);
 needed.fill(0);assert.equal(sampleRelief(tiles,needed,1.5/W,0,T),30);assert(needed[0]&&needed[1]);
 needed.fill(0);assert.equal(sampleRelief(tiles,needed,7.5/W,0,T),50);assert(needed[3]&&needed[0]);
 needed.fill(0);assert.equal(sampleRelief(tiles,needed,0,1.5/H,T),60);assert(needed[0]&&needed[4]);
 const empty=Array(8).fill(null);assert.equal(sampleRelief(empty,needed,.3,.2,T),128);
 assert.equal(sampleRelief(tiles,needed,0,1,T),100);
});
