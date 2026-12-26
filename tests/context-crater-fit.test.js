import test from 'node:test';
import assert from 'node:assert/strict';
import {IMPACT_SITE} from '../src/impact.js';
import {contextPosition,OBSERVED_FISSURE_SITE} from '../src/context-map.js';
import {CONTEXT_WIDTH_KM,CONTEXT_MAX_ZOOM,contextFocusCamera,contextTransform,contextViewport} from '../src/context-viewer.js';

const impact=contextPosition(IMPACT_SITE);
const radius=IMPACT_SITE.diameterKm/(2*CONTEXT_WIDTH_KM);

test('impact focus centers the full model rim with 3 km of room on desktop and small mobile',()=>{
 for(const z of [1,8,CONTEXT_MAX_ZOOM]){
  const camera=contextFocusCamera({x:.5,y:.5,zoom:z},IMPACT_SITE);
  for(const [w,h] of [[640,580],[390,430],[280,300]]){
   const view=contextViewport(camera,w,h);
   assert.equal(view.viewportKm,18);
   assert.deepEqual({x:view.x,y:view.y},impact);
   for(const margin of [impact.x-radius-view.left,view.right-impact.x-radius,impact.y-radius-view.top,view.bottom-impact.y-radius]){
    assert(Math.abs(margin*CONTEXT_WIDTH_KM-3)<1e-10);
   }
  }
 }
});

test('manual zoom can still reach the limit and the observed furrow still opens close',()=>{
 const frame=contextFocusCamera({x:.5,y:.5,zoom:1},IMPACT_SITE);
 const zoomed=contextTransform(frame,320,350,2*CONTEXT_MAX_ZOOM,{x:160,y:175});
 assert.equal(zoomed.zoom,CONTEXT_MAX_ZOOM);
 const furrow=contextPosition(OBSERVED_FISSURE_SITE);
 assert.deepEqual(contextFocusCamera(frame,OBSERVED_FISSURE_SITE),{...furrow,zoom:8});
 assert.deepEqual(contextFocusCamera(zoomed,OBSERVED_FISSURE_SITE),{...furrow,zoom:CONTEXT_MAX_ZOOM});
 assert.equal(contextFocusCamera(frame,{lat:0,lon:0}),null);
});
