import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {DAY,createWorld,SITES} from '../src/world.js';
import {project,detailLocation,DETAIL_TILE,MAX_ZOOM} from '../src/globe.js';
const source=JSON.parse(fs.readFileSync(new URL('../data/world.json',import.meta.url)));
const staged=JSON.parse(fs.readFileSync(new URL('./pre-merged-v5-world.json',import.meta.url)));
const v3Spec=JSON.parse(fs.readFileSync(new URL('./pre-hydrology-world.json',import.meta.url)));
const at=(w,day)=>w.sample(w.epoch+day*DAY);
const legacy=JSON.parse(fs.readFileSync(new URL('./legacy-snapshots.json',import.meta.url)));
const core=s=>Object.fromEntries(Object.entries(s).filter(([k])=>!['daily','oxygenMbar','oxygenPct','geology'].includes(k)));
const noRates=s=>Object.fromEntries(Object.entries(s).filter(([k])=>k!=='daily'));
const close=(a,b)=>assert(Math.abs(a-b)<1e-10,'balance '+a+' != '+b);
test('the published world identity, seed and genesis clock never reset',()=>{
 assert.equal(source.worldId,'mars-01');assert.equal(source.seed,241225);assert.equal(source.epoch,'2026-12-25T17:18:24.945Z');assert.deepEqual(source.genesis,legacy.source.genesis);assert.deepEqual(source.chapters.map(({fromDay,engine})=>[fromDay,engine]),[[0,'climate-v9']]);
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
 const s=at(createWorld(legacy.source),7);assert.equal(s.temp.toFixed(5),'-57.75013');assert.equal(s.pressure.toFixed(5),'15.44076');assert.deepEqual(s.notes.map(n=>[n.key,n.day]),[['genesis',0],['pressure7',1],['warm60',4]]);
});
test('a later chapter starts at its own boundary and cannot rewrite any prior snapshot',()=>{
 const changed=structuredClone(v3Spec);changed.chapters.push({id:'test-only',fromDay:120,engine:'climate-v3',heat:.2,volatiles:0});
 const a=createWorld(v3Spec),b=createWorld(changed);for(const t of [0,1.31,7,119,119.999,120])assert.deepEqual(noRates(at(a,t)),noRates(at(b,t)));
 assert.notEqual(at(a,120.1).pressure,at(b,120.1).pressure);
});
test('frozen v3 proxy could support a nonhuman settlement, but not on an unchanging cold world',()=>{
 const w=createWorld(v3Spec);assert(at(w,30).wet>0);assert.equal(at(w,30).living,0);assert.equal(at(w,90).stage,2);assert(at(w,720).sites.some(s=>s.settled));
 const cold=structuredClone(v3Spec);for(const c of cold.chapters){c.heat=0;c.volatiles=0;}assert.equal(at(createWorld(cold),720).stage,0);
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
 const base=new URL('../',import.meta.url);for(const p of ['index.html','style.css','src/app.js','src/world.js','src/globe.js','src/climate.js','src/timeline.js','src/causes.js','src/observation.js','src/solar.js','src/elevation.js','src/geology.js','src/hydrology.js','src/hydroclimate.js','src/atmosphere.js','src/airclimate.js','src/geochemistry.js','assets/mola-height.bin','data/world.json','assets/mars-viking.jpg','assets/orbit.svg'])assert(fs.statSync(new URL(p,base)).isFile(),p);
 const html=fs.readFileSync(new URL('index.html',base),'utf8');assert(!/<(?:img|script|link)\b[^>]*(?:src|href)=["'](?:https?:|\/)/i.test(html));
 const jpg=fs.readFileSync(new URL('assets/mars-viking.jpg',base));assert.equal(jpg.subarray(0,3).toString('hex'),'ffd8ff');
});


test('detailed local tiles retain latitude order, 180° seam and valid zoom',()=>{
 assert(MAX_ZOOM>=6);
 assert.deepEqual(detailLocation(0,0),{tile:0,index:0});assert.deepEqual(detailLocation(1,0),{tile:0,index:0});assert.deepEqual(detailLocation(.25,0),{tile:1,index:0});assert.deepEqual(detailLocation(.99,.5).tile,7);assert.equal(detailLocation(.5,1).index,DETAIL_TILE*(DETAIL_TILE-1));
 for(let n=0;n<8;n++){const path=new URL('../assets/detail/'+Math.floor(n/4)+'-'+n%4+'.webp',import.meta.url),f=fs.readFileSync(path);assert.equal(f.subarray(0,4).toString(),'RIFF');assert.equal(f.subarray(8,12).toString(),'WEBP');assert(f.length>50000&&f.length<400000);}
});

test('all frozen legacy snapshots are bit-for-bit unchanged, and published past is exactly the same',()=>{
 const old=createWorld(legacy.source),now=createWorld(staged);
 for(const {t,ms,state} of legacy.samples){assert.deepEqual(core(old.sample(ms)),state);if(t<=1)assert.deepEqual(core(now.sample(ms)),state);}
 assert.equal(at(now,.999).daily.engine,'climate-v1');assert.equal(at(now,1).daily.engine,'climate-v2');
 assert.equal(at(now,0).oxygenMbar,at(now,1).oxygenMbar);close(at(now,0).oxygenPct,.13);
});
test('daily causal ledger balances every displayed parameter before and after new chapter',()=>{
 const w=createWorld(JSON.parse(fs.readFileSync(new URL("./pre-atmosphere-world.json",import.meta.url))));
 for(const day of [0,1,7,30,45,65,90,120,240,365,720]){
 const a=at(w,day),b=at(w,day+1),mid=at(w,day+.26),d=a.daily;
 close(d.heat+d.greenhouse+d.cooling,d.temperature);close(d.volatiles-d.pressureLoss,d.pressure);
 close(d.oxygenSource-d.oxygenSink,d.oxygenMbar);close(b.oxygenPct-a.oxygenPct,d.oxygenPct);
 close(a.temp+.26*d.temperature,mid.temp);close(a.pressure+.26*d.pressure,mid.pressure);
 close(a.oxygenMbar+.26*d.oxygenMbar,mid.oxygenMbar);
 close((b.wet-a.wet)*100,d.waterPp);close((b.living-a.living)*100,d.lifePp);
 for(let i=0;i<3;i++){const r=d.regions[i];close(r.waterGainPp-r.waterLossPp,r.waterPp);close(r.seedPp+r.growthPp-r.lossPp,r.lifePp);
  close((b.sites[i].water-a.sites[i].water)*100,r.waterPp);close((b.sites[i].life-a.sites[i].life)*100,r.lifePp);
  if(!r.canGrow){assert.equal(r.seedPp,0);assert.equal(r.growthPp,0);}
  if(r.thermalFactor===0||r.pressureFactor===0)assert.equal(r.waterGainPp,0);
 }
 assert(a.oxygenMbar>=0&&a.oxygenMbar<=a.pressure);
 }
});
test('oxygen has no invented biogenic gain in a lifeless world; it follows wet live coverage',()=>{
 const w=createWorld(v3Spec),a=at(w,0),b=at(w,3),late=at(w,120);
 assert.equal(a.daily.oxygenMode,'reference');assert.equal(a.daily.oxygenSource,0);assert.equal(a.daily.oxygenSink,0);assert(a.daily.oxygenPct<0);
 assert.equal(b.daily.oxygenMode,'active');assert.equal(b.daily.oxygenSource,0);assert(b.daily.oxygenSink>0);assert(b.daily.oxygenMbar<0);
 assert(late.daily.oxygenSource>0&&late.daily.wetLife>0&&late.daily.oxygenMbar>0);
 const old=createWorld(legacy.source);assert.equal(at(old,120).daily.oxygenSource,0);
});
test('a frozen v3 future oxygen milestone is not in the archive until actually crossed',()=>{
 const w=createWorld(v3Spec);
 const event=at(w,365).notes.find(n=>n.key==='oxygen-bio');assert(event&&event.day>1);
 assert(!at(w,event.day-.01).notes.some(n=>n.key===event.key));assert(at(w,event.day).notes.some(n=>n.key===event.key));
});
