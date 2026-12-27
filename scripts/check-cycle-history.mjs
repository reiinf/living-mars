// Independent byte-level archive/clock equality + semantic observers after a UI-only release.
// Usage from candidate: node scripts/check-cycle-history.mjs /path/to/clean/living-mars-0.9.11
import {fileURLToPath,pathToFileURL} from 'node:url';import path from 'node:path';import assert from 'node:assert/strict';import fs from 'node:fs';
const candidate=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..'),before=process.argv[2];if(!before)throw Error('Provide path to known 0.9.11 checkout');
const json=(root,p)=>fs.readFileSync(path.resolve(root,p),'utf8'),load=(r,p)=>import(pathToFileURL(path.resolve(r,'src',p)).href);
const meta=JSON.parse(json(before,'package.json'));assert.equal(meta.version,'0.9.11');
for(const f of ['data/observation-clock.json','data/world.json'])assert.equal(json(before,f),json(candidate,f),f);
async function side(root){
 const {createWorld,DAY}=await load(root,'world.js'),{createObservationClock}=await load(root,'observation-clock.js'),{compareObservations}=await load(root,'comparison.js'),{createIntervalObserver}=await load(root,'observation-window.js');
 const w=createWorld(JSON.parse(json(root,'data/world.json'))),c=createObservationClock(w.epoch,JSON.parse(json(root,'data/observation-clock.json')));
 return {w,c,frame:d=>w.sample(w.epoch+d*DAY),t:d=>w.epoch+d*DAY,obs:createIntervalObserver(w,c),compareObservations};
}
const [a,b]=await Promise.all([side(before),side(candidate)]),ages=new Set([0,1e-7,.1,.9999999,1,1.1,42.94515798611111,43,43.000001,43.99999,44,44.5,47,68,88,179,365,687,1229,1289,1585,3652,36525]);for(let i=1;i<=38;i++)ages.add((i*i*197.125%36525)+i/500);
let views=0;
for(const d of [...ages].sort((x,y)=>x-y)){
 const af=a.frame(d),bf=b.frame(d);assert.deepEqual(af,bf,'full snapshot '+d);
 const t=a.t(d),now=a.c.firstUtc(t),beforeD=Math.max(0,d-30),tA=a.t(beforeD);
 for(const live of [false,true]){assert.deepEqual(a.obs(t,now,{live,detail:true}),b.obs(t,now,{live,detail:true}),'24h '+d);views++;}
 for(const region of [0,1,2]){assert.deepEqual(a.compareObservations(a.frame(beforeD),a.c.asOfUtc(tA),af,a.c.asOfUtc(t),region),b.compareObservations(b.frame(beforeD),b.c.asOfUtc(tA),bf,b.c.asOfUtc(t),region));views++;}
}
console.log(ages.size+' complete frames + '+views+' A/B or elapsed reports equal to 0.9.11');
