import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
const raw=f=>readFileSync(new URL(f,import.meta.url));
const json=f=>JSON.parse(raw(f));
const rows=json('./sectors.json').sectors, chk=json('./checks.json'), topo=json('./terrain.json');
const deg=v=>v*Math.PI/180, close=(a,b,t=1e-12)=>assert.ok(Math.abs(a-b)<t, `${a} vs ${b}`);
const bounds=(v,a,b)=>assert.ok(Number.isFinite(v)&&v>=a&&v<=b,`${v} outside [${a},${b}]`);
test('frozen real sector fixture is preserved',()=>{
 assert.equal(createHash('sha256').update(raw('./sectors.json')).digest('hex'),'bec7649b6e7c4086f806da44c644b23dba7d0bda58fb3d0e52ea5e11b6c1537f');
 assert.equal(new Set(rows.map(r=>r.id)).size,24);
});
test('areas, longitudes and normalized pressures close per belt',()=>{
 for(const [b,lo] of [[6,-60],[7,-55]]){
  const rr=rows.filter(r=>r.bandIndex===b);assert.equal(rr.length,12);
  for(const [i,r] of rr.entries()){
   assert.deepEqual(r.lonEast,[i*30,(i+1)*30]);assert.deepEqual(r.lat,[lo,lo+5]);
   assert.equal(r.lonEastDeg,i*30+15);assert.equal(r.latDeg,lo+2.5);
   close(r.globalAreaFraction,(Math.sin(deg(lo+5))-Math.sin(deg(lo)))/24);
  }
  close(rr.reduce((v,r)=>v+r.bandWeight*r.pFactorRelative,0),1);
 }
 close(rows.reduce((v,r)=>v+r.globalAreaFraction,0),(Math.sin(deg(-50))-Math.sin(deg(-60)))/2);
});
test('source support: missing thermal pixels excluded, distribution and intersection bounds',()=>{
 for(const r of rows){
  const a=r.bareAlbedo,t=r.night,d=r.day,c=r.commonDayMinusNight;
  bounds(r.bareAlbedoCoverage,.70,1);bounds(r.thermalInertiaCoverage,.70,.90);
  assert.equal(t.mean,r.thermalInertia); assert.equal(t.coverage,r.thermalInertiaCoverage);
  bounds(a,r.omegaConditionalRange[0],r.omegaConditionalRange[1]);
  bounds(t.mean,5,5000);for (const s of [t,d,c,r.tesNumericLambert]){
   assert.ok(s.p10p50p90[2]>=s.p10p50p90[1]&&s.p10p50p90[1]>=s.p10p50p90[0]);assert.ok(s.spatialSD>=0&&s.n>0);
  }
  assert.ok(c.n<=Math.min(d.n,t.n)&&c.n>=d.n+t.n-60000);
  assert.ok(c.coverage<=Math.min(d.coverage,t.coverage)+1e-10&&c.coverage+1e-10>=d.coverage+t.coverage-1);
  bounds(r.tesNumericLambert.coverage,0,1);
 }
 assert.equal(rows.reduce((v,r)=>v+r.night.n,0),1185834);
 assert.equal(rows.reduce((v,r)=>v+r.commonDayMinusNight.n,0),1014662);
});
test('physical orientation beats 180-degree and mirrored negative controls',()=>{
 const c=chk.albedoRegistrationProducts;
 bounds(c.trueLabelGeometry.areaWeightedR,.95,1); 
 for(const x of [c.wrong180degShift,c.wrongEastWestReflection]) assert.ok(x.areaWeightedRMS>2*c.trueLabelGeometry.areaWeightedRMS);
});
test('native comparison: pressure resolution and actual MOLA five-point support are separate',()=>{
 assert.equal(topo.requireFiveObservedCellsForSlope,true);assert.equal(topo.sectors.length,24);
 const ids=rows.map(r=>r.id);
 for(const [i,s] of topo.sectors.entries()){
  assert.equal(s.id,ids[i]);bounds(s.nativeMeasuredElevation.coverage,.95,1);
  bounds(s.directFivePixelSlopeDeg.coverage,.8,s.nativeMeasuredElevation.coverage);
  bounds(s.directFivePixelSlopeDeg.mean,0,90);bounds(Math.abs(s.nativeMinusQ16PressureFactor),0,.001);
  for(const b of Object.values(s.beamGeometryByDeclination))bounds(Math.abs(b.meanDifference192vs96),0,.002);
 }
});
test('public source manifest declares checksums, finite strips, proper endian conventions',()=>{
 const m=json('./sources.json');
 for(const [k,s] of Object.entries({...m.tes,...m.terrain})){
   const [lo,hi]=s.inclusiveRange; assert.match(s.img_url,/^https:\/\/pds-geosciences\.wustl\.edu\//);assert.match(s.label_sha256,/^[a-f0-9]{64}$/);assert.match(s.slice_sha256,/^[a-f0-9]{64}$/);
   assert.ok(lo>0&&hi>lo&&hi<s.fullBytes);
   if(k.startsWith('meg')){assert.equal(s.westEdge,0);assert.equal(s.dtype,'>i2');}
 }
});
