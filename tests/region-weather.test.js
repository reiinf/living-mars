import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {DAY,SITES,createWorld} from '../src/world.js';
import {SOL_MS,solarAt,estimateTemperature} from '../src/solar.js';
import {observation,regionWeather,displayFieldNote} from '../src/observation.js';
import {layoutRegionLabels} from '../src/region-labels.js';
const load=p=>JSON.parse(fs.readFileSync(new URL(p,import.meta.url)));
test('momentary readings use exactly the shared geographical solar kernel, while the column values and masses stay unchanged',()=>{
 const w=createWorld(load('../data/world.json'));
 for(const age of [0,.5,1.1,43.25,44.5,68.4,365,687]){
  const ms=w.epoch+age*DAY,s=w.sample(ms),sun=solarAt(w.epoch,ms),copy=structuredClone(s);
  for(const [i,geo] of SITES.entries()){
   const estimate=estimateTemperature(s,geo.lat,geo.lon,sun),moment=regionWeather(s,i,'temperature',sun),medium=observation(s,i,'temperature');
   assert.equal(moment.surfaceC,estimate.temperature);assert.equal(moment.value,estimate.temperature);
   assert.equal(moment.temperature,medium.temperature);assert.equal(moment.temperature,s.hydrology.sites[i].diagnostics.localTempC);
   assert.equal(moment.phase,estimate.phase);assert.match(moment.surfaceText,/≈ .* °C$/);
   for(const field of ['ice','water','life']){
    const old=observation(s,i,field),view=regionWeather(s,i,field,sun);
    for(const key of ['value','valueText','tone','temperature','water','life','waterCause'])assert.equal(view[key],old[key]);
    assert.equal(view.surfaceC,estimate.temperature);
   }
  }
  assert.deepEqual(s,copy);
 }
});
test('all three regions swing with the sun even at frozen climate; same geography yields colder night',()=>{
 const w=createWorld(load('../data/world.json')),s=w.sample(w.epoch+45.5*DAY);
 for(const [i,geo] of SITES.entries()){
  const phase=((-118-geo.lon)%360+360)%360/360;
  const noon=solarAt(w.epoch,w.epoch+(40+phase)*SOL_MS),midnight=solarAt(w.epoch,w.epoch+(40+phase+.5)*SOL_MS);
  const a=regionWeather(s,i,'temperature',noon),b=regionWeather(s,i,'temperature',midnight);
  assert.equal(a.phase,'day');assert.equal(b.phase,'night');assert(a.surfaceC-b.surfaceC>30);
  assert.equal(a.temperature,b.temperature);
 }
 assert.match(displayFieldNote('temperature',true),/Тепло/);
 assert.match(displayFieldNote('temperature',true),/не пороги обитаемости/);
});
test('legacy frame retains original step temperature and cannot invent an ice inventory',()=>{
 const w=createWorld(load('./pre-hydrology-world.json')),ms=w.epoch+10.2*DAY,s=w.sample(ms),sun=solarAt(w.epoch,ms);
 for(const [i] of SITES.entries()){
  const t=regionWeather(s,i,'temperature',sun);assert.equal(t.temperature,s.daily.regions[i].localTemp);
  const ice=regionWeather(s,i,'ice',sun);assert.equal(ice.value,null);assert.equal(ice.valueText,'нет учёта');
 }
});
test('compact layout avoids controls, keeps geographic anchors and prioritizes selected label',()=>{
 const opts={width:288,height:330,obstacles:[{left:8,right:232,top:42,bottom:118}],selected:1};
 const pts=[{x:158,y:159,visible:true},{x:140,y:252,visible:true},{x:164,y:95,visible:true}],copy=structuredClone(pts);
 const layout=layoutRegionLabels(pts,opts);assert.deepEqual(pts,copy);
 assert.equal(layout[2].visible,false,'caption obscures third marker');
 assert.equal(layout[1].visible,true);assert.notEqual(layout[1].side,'hidden');
 for(const [i,p] of layout.entries())if(p.side==='right')assert(pts[i].x+16+4+98<=285);else if(p.side==='left')assert(pts[i].x-16-4-98>=3);
 assert.deepEqual(layoutRegionLabels([{x:1,y:180,visible:true}],opts),[{visible:false,side:'hidden'}]);
 assert.deepEqual(layoutRegionLabels([{x:180,y:170,visible:false}],opts),[{visible:false,side:'hidden'}]);
});
