import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {ELYSIUM_CTX, OBSERVED_FISSURE_SITE, OBSERVED_FISSURE_TRACE} from '../src/context-map.js';
import {IMPACT_SITE,FRACTURE_SITE} from '../src/impact.js';
import {CONTEXT_SCENARIO_ART,contextViewport,scenarioOverlayRect,contextScreenPoint} from '../src/context-viewer.js';
// Independent reference coordinates from the actual USGS affine, not derived
// from the production projection routines or screen coordinates.
const rawEdges={west:165.18481593516637,east:166.01403990515246,north:8.564936156787367,south:7.735712186801288};
const manual=[[325,628],[350,637],[375,645],[400,656],[425,668],[450,682],[475,696],[500,709],[525,727],[550,744],[575,759],[600,772],[625,781],[650,787],[675,790],[700,791],[715,794],[730,797],[745,801],[760,805],[775,810],[790,816],[805,823],[820,829],[835,835],[850,841],[875,852],[900,863],[925,873],[950,882],[975,888]];
const pos=({lon,lat})=>[(lon-rawEdges.west)/(rawEdges.east-rawEdges.west)*1024,(rawEdges.north-lat)/(rawEdges.north-rawEdges.south)*1024];
const dist=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1]);
function nearest(p,points){let best=null;for(let i=1;i<points.length;i++){const a=points[i-1],b=points[i],v=[b[0]-a[0],b[1]-a[1]],z=Math.min(1,Math.max(0,((p[0]-a[0])*v[0]+(p[1]-a[1])*v[1])/(v[0]**2+v[1]**2))),q=[a[0]+v[0]*z,a[1]+v[1]*z];if(!best||dist(p,q)<best.dist)best={point:q,dist:dist(p,q)};}return best;}

test('scenario anchors stay fixed; separately traced visible trough is approximately five kilometres away',()=>{
 assert.deepEqual([IMPACT_SITE.lat,IMPACT_SITE.lon,IMPACT_SITE.diameterKm],[8.30,165.40,12]);assert.deepEqual([FRACTURE_SITE.lat,FRACTURE_SITE.lon],[8,165.8]);
 assert.equal(OBSERVED_FISSURE_TRACE.length,manual.length);for(let i=0;i<manual.length;i++)assert(dist(pos(OBSERVED_FISSURE_TRACE[i]),manual[i])<.15,'rounded trace geographic vertices still match raw edge coordinates');
 const f=pos(FRACTURE_SITE),q=nearest(f,manual);assert(dist(q.point,[732.9751293007995,797.7933678135465])<1e-8);assert(dist(pos(OBSERVED_FISSURE_SITE),q.point)<.001);assert(Math.abs(q.dist*.048-4.9756654872)<1e-8);
 assert.equal(ELYSIUM_CTX.pixelMetres,48);assert.equal(createHash('sha256').update(readFileSync(new URL('../assets/context/elysium-ctx-48m.webp',import.meta.url))).digest('hex'),'2d0c5058f43d5015d3364519767096568894913dfcb27ed6329d3402866a7db8','real original source stayed byte-identical');
});
test('24 km art uses the same fixed camera and cannot overlap the observed trough focus',()=>{
 const center=pos(IMPACT_SITE).map(v=>v/1024),half=12000/(48*1024);for(const [k,v] of Object.entries({left:center[0]-half,right:center[0]+half,top:center[1]-half,bottom:center[1]+half}))assert(Math.abs(CONTEXT_SCENARIO_ART[k]-v)<1e-12);
 for(const [w,h] of [[700,700],[294,294],[700,420]])for(const zoom of [1,2.1,8,12.8]){
  const view=contextViewport({zoom,x:center[0],y:center[1]},w,h),art=scenarioOverlayRect(view),p=contextScreenPoint(IMPACT_SITE,view);
  assert(art);assert(Math.abs(art.x+art.width/2-p.x)<1e-8&&Math.abs(art.y+art.height/2-p.y)<1e-8,'same map geometry');assert(Math.abs(art.width*view.kmPerCssPixel-24)<1e-8);assert(Math.abs(art.height-art.width)<1e-8);
 }
 const real=pos(OBSERVED_FISSURE_SITE).map(v=>v/1024);for(const zoom of [8,12.8])assert.equal(scenarioOverlayRect(contextViewport({zoom,x:real[0],y:real[1]},700,700)),null,'no fictitious crater at separate observed line');
});
