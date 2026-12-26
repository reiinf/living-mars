import test from 'node:test';
import assert from 'node:assert/strict';
import {ELYSIUM_CTX,contextPosition} from '../src/context-map.js';
import {IMPACT_SITE,FRACTURE_SITE} from '../src/impact.js';
test('fictional markers align to verified real-image pixel edges but never alter the source',()=>{
 const near=(a,b)=>assert(Math.abs(a-b)<.5,`${a} != ${b}`),a=contextPosition(IMPACT_SITE),b=contextPosition(FRACTURE_SITE);
 near(a.x*1024,266.1);near(a.y*1024,327.2);near(b.x*1024,759.8);near(b.y*1024,697.5);
 assert.deepEqual(contextPosition({lat:ELYSIUM_CTX.north,lon:ELYSIUM_CTX.west}),{x:0,y:0});
 assert.deepEqual(contextPosition({lat:ELYSIUM_CTX.south,lon:ELYSIUM_CTX.east}),{x:1,y:1});
 assert.equal(contextPosition({lat:7.7,lon:166.19}),null); // the real Zunil lies outside this crop
 assert.equal(contextPosition({lat:NaN,lon:165.4}),null);
});
