import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync as fs} from 'node:fs';
import {createRegionalWaterExperiment as create} from '../src/regional-water.js';
import {createWorld,DAY,SITES} from '../src/world.js';
import {heightAt} from '../src/elevation.js';
const TM=273.16,PT=611.657,RV=461.5;
const near=(x,y,e=1e-10)=>assert.ok(Number.isFinite(x)&&Math.abs(x-y)<=e,`${x} != ${y} ± ${e}`);
const base={areaM2:1,airDepthM:100,liquidKg:0,vaporKg:0,iceKg:0,heatJ:0,sinkJ:0,heatW:0,sinkW:0};
function frost(){return {mode:'frost',airK:205,windWorkJ:10,cells:[{...base,id:'source',elevationM:0,iceK:215,iceKg:.00917,heatJ:30000,heatW:10},
  {...base,id:'trap',elevationM:20,iceK:180,sinkJ:30000,sinkW:10}],links:[{from:'source',to:'trap',exchangeM3s:.05}]};}
const saturatedVapor=(areaM2)=>PT*areaM2/(RV*TM); // finite headspace 1 m high
function wet(){const c=(id,areaM2,elevationM,retentionKgM2)=>({...base,airDepthM:1,areaM2,id,elevationM,retentionKgM2,
  vaporKg:saturatedVapor(areaM2),dryGasPressurePa:1000-PT,iceK:268.16,bedK:TM});
 return {mode:'melt',airK:TM,windWorkJ:0,cells:[{...c('ridge',10,20,.2),iceKg:10,heatJ:3440000,heatW:100},c('foot',5,5,.2),c('basin',5,0,0)],
   links:[{from:'ridge',to:'foot',capacityKgS:.001},{from:'foot',to:'basin',capacityKgS:.001}]};}
const run=(input,steps,dt)=>{const ex=create(input);let state=ex.initial(),last;const initial=ex.inventory(state);
  for(let i=0;i<steps;i++){last=ex.advance(state,dt);near(last.massResidualKg,0,1e-10);near(last.energyResidualJ,0,1e-6);state=last.state;
    for(const v of state.patches)assert(Object.values(v).every(k=>k>=0&&Number.isFinite(k)));
  }const end=ex.inventory(state);near(end.massKg,initial.massKg,1e-9);near(end.energyJ,initial.energyJ,1e-5);return {ex,state,last};};

test('measured kind of process, not measured flux: finite vapour moves uphill and deposits, no liquid',()=>{
 const {state,last}=run(frost(),60,60),[src,trap]=state.patches;
 near(trap.ice,.00238925793993588,1e-11);near(src.ice,.005309659692113257,1e-11);
 near(state.windWorkJ,10-3.71*20*(trap.vapor+trap.ice),1e-11);assert(src.ice>0&&trap.ice>0);
 assert.equal(src.liquid+trap.liquid,0);assert.equal(last.regionAreaM2,null);
});
test('no wet parcel, no energy, no wind, no cooling, no relief work: distinct null outcomes',()=>{
 for(const tag of ['no-water','no-heat','no-wind','no-sink','no-work']){
  const x=frost();if(tag==='no-water')x.cells[0].iceKg=0;if(tag==='no-heat')x.cells[0].heatJ=0;
  if(tag==='no-wind')x.links[0].exchangeM3s=0;if(tag==='no-sink')x.cells[1].sinkJ=0;if(tag==='no-work')x.windWorkJ=0;
  const {state}=run(x,60,60);near(state.patches[1].ice,0);if(tag==='no-sink')assert(state.patches[1].vapor>0);
 }
});
test('equal dry winds do not invent vapour; warmer receiver does not frost when undersaturated',()=>{
 const x=frost();x.cells[1].iceK=230;const {state}=run(x,60,60);assert.equal(state.patches[1].ice,0);assert(state.patches[1].vapor>0);
 const y=frost();y.cells.forEach(a=>{a.iceKg=0;a.vaporKg=.0001;a.heatJ=a.sinkJ=0;});const out=run(y,20,60);assert(out.last.moves.every(v=>v.kg===0));
});
test('finite heat, sink, and uphill work cannot be refilled by substeps; converges under shorter timesteps',()=>{
 const x=frost();x.cells[0].heatJ=500;x.cells[1].sinkJ=90;x.windWorkJ=.002;
 const {state}=run(x,240,30);near(state.patches[0].heatJ,0,1e-8);assert(state.sinkAbsorbedJ<=90+1e-8);assert(state.windWorkJ<1e-12);
 const a=run(frost(),60,60).state.patches[1].ice,b=run(frost(),600,6).state.patches[1].ice,c=run(frost(),1200,3).state.patches[1].ice;
 assert(Math.abs(c-b)<Math.abs(b-a));assert(Math.abs(c-b)/c<.01);
});
test('10 kg preexisting ice, paid 3.44 MJ: retention on two patches then 7 kg reaches endorheic basin',()=>{
 const x=wet(),{state,ex}=run(x,24,3600);assert.deepEqual(state.patches.map(v=>v.liquid),[2,1,7]);
 assert(state.patches.every(a=>a.ice===0));near(state.dissipatedJ,575.05,1e-6);near(state.patches[0].heatJ,0,1e-6);
 near(ex.inventory(state).massKg,10+saturatedVapor(20));state.patches.forEach((v,i)=>near(v.vapor,x.cells[i].vaporKg));
});
test('no runoff in cold, thin-air or dry-air bound, no route uphill or level; an existing film below retention is no river',()=>{
 for(const [which,reason] of [['cold','cold-bed'],['low','low-total-pressure'],['dry','humidity-outside-no-evaporation-test'],['hot','outside-isothermal-front']]){
  const x=wet();if(which==='cold')x.cells[0].bedK=220;if(which==='hot')x.cells[0].bedK=290;if(which==='low'){x.cells[0].vaporKg=0;x.cells[0].dryGasPressurePa=100;}
  if(which==='dry'){x.cells[0].vaporKg=0;x.cells[0].dryGasPressurePa=1000;}
  const {state,last}=run(x,48,1800);assert.equal(last.phases[0].blocked,reason);assert(state.patches.every(v=>v.liquid===0));assert.equal(state.patches[0].heatJ,x.cells[0].heatJ);
 }
 for(const z of [20,30]){const x=wet();x.cells[1].elevationM=z;assert.equal(run(x,24,3600).state.patches[2].liquid,0);}
 const y=wet();y.cells[0].heatJ=344000;assert.deepEqual(run(y,24,3600).state.patches.map(v=>v.liquid),[1,0,0]);
});
test('blocked receiving window never consumes donor, no multiple hops per transport sweep, can inspect missing link',()=>{
 const x=wet();const v=x.cells[0];v.iceKg=0;v.liquidKg=10;v.heatJ=0;
 assert.deepEqual(run(x,1,10000).state.patches.map(p=>p.liquid),[2,8,0]);assert.deepEqual(run(x,2,10000).state.patches.map(p=>p.liquid),[2,1,7]);
 x.cells[1].bedK=220;assert.deepEqual(run(x,2,10000).state.patches.map(p=>p.liquid),[10,0,0]);x.links=[];
 assert.deepEqual(run(x,2,10000).state.patches.map(p=>p.liquid),[10,0,0]);
});
test('transport is limited by the common donor on branching graphs; reversing edge order does not change stocks',()=>{
 for(const fr of [true,false]){const x=fr?frost():wet();if(fr)x.cells.push({...x.cells[1],id:'third',elevationM:40});
  x.links.push(fr?{from:'source',to:'third',exchangeM3s:100}:{from:'ridge',to:'basin',capacityKgS:10});
  const y=structuredClone(x);y.links.reverse();const a=run(x,70,900).state,b=run(y,70,900).state;
  a.patches.forEach((v,i)=>Object.keys(v).forEach(k=>near(v[k],b.patches[i][k],1e-9)));
 }
});
test('unknown contributing area is not one square metre or the area of Mars, bad topology/inputs rejected; zero time pure',()=>{
 const x=frost(),a=create(x),s=a.initial();assert.deepEqual(a.advance(s,0).state,s);a.advance(s,100);assert.deepEqual(a.initial(),s);
 for(const edit of [u=>u.cells[0].areaM2=null,u=>u.cells[0].areaM2=0,u=>u.cells[1].id='source',u=>u.links.push({...u.links[0]}),u=>u.links[0].to='bogus',u=>u.cells[0].heatJ=-1,u=>u.cells[1].airDepthM=NaN]){const y=frost();edit(y);assert.throws(()=>create(y),RangeError);}
 assert.throws(()=>a.advance(s,-1),RangeError);
});
test('current live three-column replay: distinguish first liquid from excess and a nonexistent Olympus surface flow',()=>{
 // Freeze the published 0.9.7 forecast instead of forcing future chapters to reproduce this path.
 const w=createWorld({schema:1,worldId:'mars-01',epoch:'2026-12-25T17:18:24.945Z',seed:241225,genesis:{temperatureC:-63,pressureMbar:6.36},geology:{gasMbarEq:260,heatDegreeEq:600},
   chapters:[{id:'first-light',fromDay:0,engine:'climate-v1',heat:1,volatiles:1},{id:'species-ledger',fromDay:1,engine:'climate-v5',heat:1,volatiles:1}]}),firstL={},firstE={},peaks={};
 for(let d=1;d<=2400;d++) for(const [i,v] of w.sample(w.epoch+d*DAY).hydrology.sites.entries()){
  const id=SITES[i].id;if(v.liquid>1e-6)firstL[id]??=d;if(v.diagnostics.exposedLiquidKgM2>1e-6)firstE[id]??=d;peaks[id]=Math.max(peaks[id]??0,v.liquid);
 }assert.deepEqual(firstL,{hellas:44,valles:47,olympus:179});assert.deepEqual(firstE,{hellas:65,valles:67});near(peaks.olympus,.12018783687654414,1e-8);
 const grid=fs(new URL('../assets/mola-height.bin',import.meta.url));near(heightAt(grid,18.4,-134),19443.75,1e-6);near(heightAt(grid,18.4,-134.5),18562.5,1e-6);
});
