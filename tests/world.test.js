import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {DAY,createWorld,SITES} from '../src/world.js';
import {project,detailLocation,DETAIL_TILE,MAX_ZOOM} from '../src/globe.js';
const source=JSON.parse(fs.readFileSync(new URL('../data/world.json',import.meta.url)));
const at=(w,day)=>w.sample(w.epoch+day*DAY);
test('the published world identity, seed and genesis clock never reset',()=>{
 assert.equal(source.worldId,'mars-01');assert.equal(source.seed,241225);assert.equal(source.epoch,'2026-12-25T17:18:24.945Z');
});
test('day zero is one lifeless Mars, modern baseline; pre-genesis clocks cannot go negative',()=>{
 const w=createWorld(source),s=at(w,0);assert.equal(s.temp,-63);assert.equal(s.pressure,6.36);assert.equal(s.wet,0);assert.equal(s.living,0);assert.equal(s.stage,0);assert.equal(s.notes.length,1);assert.deepEqual(at(w,-2),s);assert.equal(s.sites.some(r=>r.settled),false);
});
test('elapsed time advances without a browser session; rewinding and separate observers agree',()=>{
 const a=createWorld(source),b=createWorld(source);
 at(a,.4);at(a,1);at(a,250.8);for(const d of [0,.001,4.7,30,70.05])assert.deepEqual(at(a,d),at(b,d));
 assert(at(a,.5).pressure>at(a,0).pressure);assert(at(a,.5).pressure<at(a,1).pressure);
});
test('first-week climate history is a pinned baseline for future releases',()=>{
 const s=at(createWorld(source),7);assert.equal(s.temp.toFixed(5),'-57.75013');assert.equal(s.pressure.toFixed(5),'15.44076');assert.deepEqual(s.notes.map(n=>[n.key,n.day]),[['genesis',0],['pressure7',1],['warm60',4]]);
});
test('a later chapter starts at its own boundary and cannot rewrite any prior snapshot',()=>{
 const changed=structuredClone(source);changed.chapters.push({id:'test-only',fromDay:120,engine:'climate-v1',heat:.2,volatiles:0});
 const a=createWorld(source),b=createWorld(changed);for(const t of [0,1.31,7,119,119.999,120])assert.deepEqual(at(a,t),at(b,t));
 assert.notEqual(at(a,120.1).pressure,at(b,120.1).pressure);
});
test('environment can support a nonhuman settlement, but not on an unchanging cold world',()=>{
 const w=createWorld(source);assert(at(w,30).wet>0);assert.equal(at(w,30).living,0);assert.equal(at(w,90).stage,2);assert(at(w,720).sites.some(s=>s.settled));
 const cold=structuredClone(source);cold.chapters[0].heat=0;cold.chapters[0].volatiles=0;assert.equal(at(createWorld(cold),720).stage,0);
});
test('journal contains actual crossed milestones once; history view cannot leak future entries',()=>{
 const w=createWorld(source);const late=at(w,720),keys=late.notes.map(n=>n.key);assert.equal(new Set(keys).size,keys.length);assert(late.notes.every((n,i)=>n.day<=720&&(!i||n.day>=late.notes[i-1].day)));
 for(const d of [0,.99,4,30,65])assert(at(w,d).notes.every(n=>n.day<=Math.floor(d)));
 const s=at(w,0);s.notes[0].title='changed';s.sites[0].water=999;assert.notEqual(at(w,0).notes[0].title,'changed');assert.equal(at(w,0).sites[0].water,0);
});
test('rejects invalid epochs, invalid forcing and retrograde chapters',()=>{
 for(const bad of [{...source,epoch:'bad'},{...source,chapters:[]},{...source,chapters:[...source.chapters,{...source.chapters[0]}]},{...source,chapters:[{...source.chapters[0],heat:-1}]}])assert.throws(()=>createWorld(bad));
 assert.throws(()=>createWorld(source).sample(NaN));
});
test('atlas features project to the front centre at their own longitude and latitude',()=>{
 for(const p of SITES){const [x,y,z]=project(p.lat,p.lon,p.lat*Math.PI/180,p.lon*Math.PI/180);assert(Math.abs(x)<1e-10&&Math.abs(y)<1e-10&&Math.abs(z-1)<1e-10);}
});
test('application assets resolve under a project subpath with no remote runtime dependencies',()=>{
 const base=new URL('../',import.meta.url);for(const p of ['index.html','style.css','src/app.js','src/world.js','src/globe.js','data/world.json','assets/mars-viking.jpg','assets/orbit.svg'])assert(fs.statSync(new URL(p,base)).isFile(),p);
 const html=fs.readFileSync(new URL('index.html',base),'utf8');assert(!/<(?:img|script|link)\b[^>]*(?:src|href)=["'](?:https?:|\/)/i.test(html));
 const jpg=fs.readFileSync(new URL('assets/mars-viking.jpg',base));assert.equal(jpg.subarray(0,3).toString('hex'),'ffd8ff');
});


test('detailed local tiles retain latitude order, 180° seam and valid zoom',()=>{
 assert(MAX_ZOOM>=6);
 assert.deepEqual(detailLocation(0,0),{tile:0,index:0});assert.deepEqual(detailLocation(1,0),{tile:0,index:0});assert.deepEqual(detailLocation(.25,0),{tile:1,index:0});assert.deepEqual(detailLocation(.99,.5).tile,7);assert.equal(detailLocation(.5,1).index,DETAIL_TILE*(DETAIL_TILE-1));
 for(let n=0;n<8;n++){const path=new URL('../assets/detail/'+Math.floor(n/4)+'-'+n%4+'.webp',import.meta.url),f=fs.readFileSync(path);assert.equal(f.subarray(0,4).toString(),'RIFF');assert.equal(f.subarray(8,12).toString(),'WEBP');assert(f.length>50000&&f.length<400000);}
});
