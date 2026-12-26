import test from 'node:test';
import assert from 'node:assert/strict';
import {renderExtent,cameraPreview,MOTION_SETTLE_MS,MOTION_FRAME_MS,MOVING_EDGE,SETTLED_EDGE,MIN_ZOOM,MAX_ZOOM} from '../src/globe.js';

// The final atlas buffer is bit-for-bit the same extent as the released
// pre-pacing renderer, on every screen/DPR/zoom. Rendering previews are not
// a hidden change to geographic radius or maximum zoom.
function oldSettled(width,height,dpr,zoom){
 const cap=zoom>1.5?1600:1000,res=Math.min(dpr||1,cap/Math.max(width,height));
 return {w:Math.max(1,Math.round(width*res)),h:Math.max(1,Math.round(height*res))};
}
test('settled extent unchanged at desktop, fullscreen and mobile DPRs',()=>{
 assert.deepEqual(SETTLED_EDGE,{overview:1000,detail:1600});
 assert.equal(MIN_ZOOM,.78);assert.equal(MAX_ZOOM,12.8);
 for(const [w,h] of [[1919,1079],[1440,900],[703,488],[356,314],[412,892],[2560,1440],[768,1024]])
  for(const zoom of [.78,1,1.5,1.5001,2.4,6.4,12.8])
   for(const dpr of [.75,1,1.25,2,3])assert.deepEqual(renderExtent(w,h,dpr,zoom),oldSettled(w,h,dpr,zoom));
});
test('interactive fullscreen zoom reduces the number of pixels sharply and only during motion',()=>{
 assert.deepEqual(MOVING_EDGE,{wide:600,small:520});
 const full=renderExtent(1919,1079,1,12.8),moving=renderExtent(1919,1079,1,12.8,true);
 assert.deepEqual(full,{w:1600,h:900});assert.deepEqual(moving,{w:600,h:337});
 assert(moving.w*moving.h<full.w*full.h*.15);
 for(const [w,h,dpr] of [[390,844,3],[320,760,2],[800,430,1],[1440,900,2],[2560,1440,1.5]]){
  const before=renderExtent(w,h,dpr,3),during=renderExtent(w,h,dpr,3,true);
  assert(during.w<=before.w&&during.h<=before.h);
  assert(Math.max(during.w,during.h)<=MOVING_EDGE[w>700?'wide':'small']);
  assert(Math.abs(during.w/during.h-w/h)<.012);
 }
});
test('wheel/keyboard settling, drag/pinch/focus, normal spin and deep spin have explicit display quality modes',()=>{
 const base={spin:false,goal:false,pointers:0,now:1000,motionUntil:1000,zoom:6.4};
 assert.equal(cameraPreview(base),false);
 assert.equal(cameraPreview({...base,motionUntil:1000+MOTION_SETTLE_MS}),true);
 assert.equal(cameraPreview({...base,now:1000+MOTION_SETTLE_MS,motionUntil:1000+MOTION_SETTLE_MS}),false);
 assert.equal(cameraPreview({...base,pointers:1}),true);assert.equal(cameraPreview({...base,pointers:2}),true);
 assert.equal(cameraPreview({...base,goal:true}),true);
 assert.equal(cameraPreview({...base,spin:true,zoom:1}),false);
 assert.equal(cameraPreview({...base,spin:true,zoom:1.5}),false);
 assert.equal(cameraPreview({...base,spin:true,zoom:1.51}),true);
 assert.equal(cameraPreview({...base,spin:true,zoom:6.4}),true);
 assert(MOTION_FRAME_MS>=16&&MOTION_FRAME_MS<=45);assert(MOTION_SETTLE_MS>=120&&MOTION_SETTLE_MS<=250);
});
