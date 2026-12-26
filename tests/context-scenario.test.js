import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {IMPACT_SITE,FRACTURE_SITE,distanceKm} from '../src/impact.js';
import {contextPosition,OBSERVED_FISSURE_SITE,OBSERVED_FISSURE_TRACE} from '../src/context-map.js';
import {CONTEXT_WIDTH_KM,CONTEXT_SCENARIO_ART,contextViewport,contextMapPoint,contextScreenPoint,scenarioOverlayRect,createContextScenarioLayer} from '../src/context-viewer.js';
const near=(a,b,tol=1e-10)=>assert(Math.abs(a-b)<tol,`${a} != ${b}`);
const flush=()=>new Promise(r=>setImmediate(r));

test('artwork is physically registered to the original fictional impact, not an observed CTX source',()=>{
 const root=new URL('../assets/context/scenario/',import.meta.url),meta=JSON.parse(fs.readFileSync(new URL('manifest.json',root))),bytes=fs.readFileSync(new URL(meta.image.file,root));
 assert.equal(meta.kind,'fictional-ai-art-overlay');assert.equal(meta.image.bytes,bytes.length);assert.equal(createHash('sha256').update(bytes).digest('hex'),meta.image.sha256);
 assert.equal(meta.image.width,1254);assert.equal(meta.image.height,1254);assert.match(meta.image.format,/RGBA lossless/);assert.equal(meta.alpha.outsideAlpha,0);
 const art=CONTEXT_SCENARIO_ART,center=contextPosition(IMPACT_SITE);assert.equal(art.src,'./assets/context/scenario/'+meta.image.file);
 for(const k of ['left','top','right','bottom'])near(art[k],meta.placement.normalizedBounds[k]);
 near((art.right-art.left)*CONTEXT_WIDTH_KM,24);near((art.bottom-art.top)*CONTEXT_WIDTH_KM,24);near((art.left+art.right)/2,center.x);near((art.top+art.bottom)/2,center.y);
 assert.equal(IMPACT_SITE.diameterKm,12);assert.equal(meta.placement.nominalDiameterKm,12);assert(meta.alpha.maxActualNonzeroRadiusKm<10);
});

test('overlay shares real map affine at overview, deep zoom, partial and rectangular view; no art in remote view',()=>{
 const center=contextPosition(IMPACT_SITE),actual=contextPosition(OBSERVED_FISSURE_SITE);
 for(const [zoom,x,y,width,height] of [[1,.5,.5,700,700],[3,center.x,center.y,950,500],[8,center.x,center.y,688,688],[2,.54,.35,300,800]]){
  const view=contextViewport({zoom,x,y},width,height),rect=scenarioOverlayRect(view);assert(rect);
  const from=contextMapPoint(view,rect.x,rect.y),to=contextMapPoint(view,rect.x+rect.width,rect.y+rect.height),mark=contextScreenPoint(IMPACT_SITE,view);
  near(from.x,CONTEXT_SCENARIO_ART.left);near(from.y,CONTEXT_SCENARIO_ART.top);near(to.x,CONTEXT_SCENARIO_ART.right);near(to.y,CONTEXT_SCENARIO_ART.bottom);
  near(rect.x+rect.width/2,mark.x);near(rect.y+rect.height/2,mark.y);near(rect.width*view.kmPerCssPixel,24);near(rect.height*view.kmPerCssPixel,24);
 }
 assert.equal(scenarioOverlayRect(contextViewport({zoom:8,x:actual.x,y:actual.y},700,700)),null);
 assert.equal(scenarioOverlayRect(null),null);
});

test('observed fissure guide remains separate from unchanged fictional zone, in the same map projection',()=>{
 assert.deepEqual([FRACTURE_SITE.lat,FRACTURE_SITE.lon],[8,165.8]);assert.equal(FRACTURE_SITE.fictional,true);
 const d=distanceKm(FRACTURE_SITE,OBSERVED_FISSURE_SITE);assert(d>4.8&&d<5.2);assert(OBSERVED_FISSURE_SITE.lat<FRACTURE_SITE.lat);
 assert.equal(OBSERVED_FISSURE_TRACE.length,31);
 assert(OBSERVED_FISSURE_TRACE.every(p=>contextPosition(p)));assert(OBSERVED_FISSURE_TRACE.every((p,i)=>i===0||p.lon>OBSERVED_FISSURE_TRACE[i-1].lon));
 const n=contextPosition(OBSERVED_FISSURE_SITE),view=contextViewport({zoom:8,x:n.x,y:n.y},600,600),p=contextScreenPoint(OBSERVED_FISSURE_SITE,view);
 near(p.x,300);near(p.y,300);assert(p.visible);assert.equal(contextScreenPoint(FRACTURE_SITE,view).visible,false);
});

test('scenario layer is lazy, cached within modal, and cannot publish an abandoned delayed bitmap',async()=>{
 const requests=[],closed=[];let renders=0;
 const layer=createContextScenarioLayer({load:signal=>new Promise((resolve,reject)=>requests.push({signal,resolve,reject})),onChange:()=>renders++});
 assert.deepEqual(layer.get(),{enabled:false,status:'off',bitmap:null});assert.equal(requests.length,0);
 assert(layer.setEnabled(true));await flush();assert.equal(requests.length,1);assert.equal(layer.get().status,'loading');assert.equal(layer.get().bitmap,null);
 layer.setEnabled(false);assert(requests[0].signal.aborted);assert.deepEqual(layer.get(),{enabled:false,status:'off',bitmap:null});
 layer.setEnabled(true);await flush();assert.equal(requests.length,2);
 requests[0].resolve({close:()=>closed.push('old')});await flush();assert.deepEqual(closed,['old']);assert.equal(layer.get().status,'loading');
 const image={close:()=>closed.push('current')};requests[1].resolve(image);await flush();assert.deepEqual(layer.get(),{enabled:true,status:'ready',bitmap:image});
 layer.setEnabled(false);assert.equal(layer.get().bitmap,null);assert.deepEqual(closed,['old']);
 layer.setEnabled(true);assert.equal(layer.get().bitmap,image);assert.equal(requests.length,2);assert(renders>=5);
 layer.close();assert.deepEqual(closed,['old','current']);assert.deepEqual(layer.get(),{enabled:false,status:'off',bitmap:null});
});

test('art failure exposes no drawable bitmap; explicit retry and modal close are safe',async()=>{
 const requests=[],closed=[];const layer=createContextScenarioLayer({load:signal=>new Promise((resolve,reject)=>requests.push({signal,resolve,reject}))});
 layer.setEnabled(true);await flush();requests[0].reject(new Error('missing image'));await flush();assert.deepEqual(layer.get(),{enabled:true,status:'error',bitmap:null});
 layer.setEnabled(false);layer.setEnabled(true);await flush();assert.equal(requests.length,2);layer.close();assert(requests[1].signal.aborted);
 requests[1].resolve({close:()=>closed.push('aborted')});await flush();assert.deepEqual(closed,['aborted']);assert.deepEqual(layer.get(),{enabled:false,status:'off',bitmap:null});
});
