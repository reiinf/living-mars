import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {createWorld,DAY} from '../src/world.js';
import {scenarioPreview} from '../src/laboratory.js';
// Published 0.8.1 used this exact v5 forecast specification. In a future
// physical chapter, this fixture still replays the original scenario branch.
const raw=fs.readFileSync(new URL('./pre-energy-world.json',import.meta.url));
const canonical=x=>x===null||typeof x!=='object'?x:Array.isArray(x)?x.map(canonical):Object.fromEntries(Object.keys(x).sort().map(k=>[k,canonical(x[k])]));
const hash=x=>createHash('sha256').update(JSON.stringify(canonical(x))).digest('hex');
// Independently captured from the frozen 0.8.1 sources before this release.
// Millisecond offsets include the historical estimate and next-day V entry
// before/exact/after, alongside the old fixture's long-horizon forecasts.
const golden=[
 [0,'8439ff2e782546e34c738e41b4dd40b67a7655b4b1d988cf0dfe10d8464cfe13',null],
 [1,'4c67e3a91995a006a6615f82f470e435688d23be69a1fd8fb75514a28fdc90e4',null],
 [40608000,'482c761634f3810020a60e9a98a2ce4014a26717c56aa132f53b1a1e8da5c5f8',null],
 [41032054,'6105014b6fbb3ff39792c27462487c8d4e509ebb3a0bd1bdc15f9523011d0f7e',null],
 [41032055,'04c90da632ae14ab44548a7e60148814386c019cf3d1e6ca410bb3cf8f831c22','ef7a5ab94e934be1ee4bf8aac32ab10833565d161921aeea729365444c86c16c'],
 [41032056,'c66c2d92dbc07119c5e0326b22b8ab0cf05c9de7fbb254cd6b27fffb7f7faae2','0535b432beaafa30b537afbd8e6022662ceddc5997e5a2b0c7824a776a10e4b0'],
 [47520000,'2b815281b7395e9e9eefd9fc70bf83c1676775057a76447a638c9cbe2531b437','3fe0f9e4db76a248cd7b50a003c4ca27e6205919de675b0bed710dd71d5caeec'],
 [64800000,'2730527d314cd3081fb0b2b6db683140d6ba71a16633d8e14e376ea97e091694','2dfc4b63d31eaa64167c9722956e9315d711ebf54764945fe68d533fadd9f2ee'],
 [86399999,'08f30c08df45842dd5ae6d6f4e12ad7a29e718ff222526d8e17d8181b86039b3','7b52cdace656ea430c9415a139d423917d01694fcd2988c42aeddece940772e6'],
 [86400000,'be82a5da2dfccae2a4e7883f4ff7fbf0cf607e9297620dfac66fbe7f87d3dedb',null],
 [86400001,'63fdf9b7a5183b45b4b90562d3f22d1d96ca986f3169eb5532992a7018cd25ca',null],
 [108000000,'db6f326f06d6b36659c19b0d82190458385e25419c18910078986ce3b87c708a',null],
 [3715200000,'2ea6ca106ba4a545cdd2360f259689eb66c79907cbe431d2b01a1441f9374d67',null],
 [9097920000,'fde42fec30a2057e3e400d51e0dacf763effc0d35e791cf2dc9c003fa2eb5d05',null],
 [31557600000,'17350dac518220db74eca0ad4a248bab554e300463753324ef983ab4cb3a979f',null],
 [3155760000000,'75cb1c46e376d428d6014a4a2824dbe7d09251a5475e1f4de23b6ecd3a35490b',null]
];

test('0.8.1 archive/estimate gates are still exactly replayable, including the first V millisecond',()=>{
 assert.equal(createHash('sha256').update(raw).digest('hex'),'018c14b45a125d3ae5b058f081c26717d112c0eacd83787a8e8f403c49ed68f8');
 const w=createWorld(JSON.parse(raw));
 for(const [offset,expected,estimate] of golden.slice().reverse()){
  const ms=w.epoch+offset,s=w.sample(ms);assert.equal(hash(s),expected,`world ${offset}`);assert.equal(s.living,0);
  for(const mode of ['live','archive']){const p=scenarioPreview(s,{mode,ms});if(estimate){assert(p);assert.equal(hash({species:p.species,meanMolarMass:p.meanMolarMass,columns:p.columns}),estimate,`estimate ${offset} ${mode}`);}else assert.equal(p,null);}
  assert.equal(hash(s),expected,'observer cannot modify archived state');
 }
 const opening=w.sample(w.epoch+DAY);assert.equal(opening.temp,-62.28519576349711);assert.equal(opening.pressure,7.579582902242991);assert.equal(opening.oxygenMbar,.008268);assert.equal(opening.geology.gas,258.780417097757);assert.equal(opening.geology.heat,599.2854219510072);
 const pre=w.sample(w.epoch+DAY-1);assert.equal(pre.atmosphere,undefined);assert.equal(pre.hydrology,undefined);
 for(const q of [opening,w.sample(w.epoch+DAY+1),w.sample(w.epoch+36525*DAY)]){
  assert.equal(q.living,0);assert(!q.notes.some(n=>/^(life-|city-|oxygen-bio)/.test(n.key)));assert(q.hydrology.sites.every((c,i)=>Math.abs(c.ice+c.liquid+c.vapor-[8,24,2][i])<1e-8));
  const pools=q.atmosphere.state,start=opening.atmosphere.state;assert(Math.abs(Object.values(pools.air).reduce((a,b)=>a+b,0)-q.pressure)<1e-8);assert(Math.abs(Object.values(pools.deep).reduce((a,b)=>a+b,0)-q.geology.gas)<1e-8);
  for(const k of Object.keys(pools.air)){const keys=['air','deep','bound','escaped'],total=keys.reduce((a,p)=>a+pools[p][k],0),before=keys.reduce((a,p)=>a+start[p][k],0);assert(keys.every(p=>Number.isFinite(pools[p][k])&&pools[p][k]>=0));assert(Math.abs(total-before)<1e-7);}
 }
});
