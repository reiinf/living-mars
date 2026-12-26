import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {ICE_CONTEXT_PATH,ICE_UNITS,iceContextAt,loadIceContext,parseIceContext} from '../src/ice-context.js';
const file=new URL('../assets/ice-context/index.json',import.meta.url),bytes=readFileSync(file);
const raw=JSON.parse(bytes),context=parseIceContext(raw);
test('shipped data matches the independently downloaded artifact and source provenance',()=>{
 assert.equal(createHash('sha256').update(bytes).digest('hex'),'88cb9a55dc1351ff9112a77a6b3f2f85146e96940398314b2e79d584097c5deb');
 assert.equal(raw.polar.source.sha256,'a05633174da2d85dd9b1647b5d7c77d29d74d937912497dd5d7d8e628d3ee746');
 assert.equal(raw.water.source.sha256,'5cec0d637755ddb7a451f58d7b24b6fb34f081e3391b40cdfca5410200da0236');
 assert.equal(context.polar.codes.length,1036800);assert.equal(context.water.wtPct.length,2592);
 assert.equal(raw.water.validCells,1508);assert.equal(raw.polar.source.featureCount,43);
 for(const {polygonKm2,rasterCellKm2} of Object.values(raw.polar.areaCheck)){
   assert(Math.abs(rasterCellKm2/polygonKm2-1)<.01,'independent polygon/raster area check');
 }
});
test('north and south residual units differ, and poles have no GRS value',()=>{
 const n=iceContextAt(context,89.8,0),s=iceContextAt(context,-89.8,0);
 assert.equal(n.polar.code,1);assert.equal(s.polar.code,2);
 assert.match(n.polar.label,/водяной/);assert.match(s.polar.label,/CO₂/);
 assert.equal(n.waterEquivalent,null);assert.equal(s.waterEquivalent,null);
 assert.equal(iceContextAt(context,85,179.9).polar.code,3);
 assert.equal(iceContextAt(context,85,-179.9).polar.code,3);
 assert.equal(iceContextAt(context,90,52).waterEquivalent,null);
 assert.equal(iceContextAt(context,-90,-110).waterEquivalent,null);
});
test('source table samples at current and origin sites, H2O wt percent not local kg/m²',()=>{
 const sites=[
  [-13.9,-58.6,3.306,.316,.366,-12.5,-57.5],
  [-42.4,70.5,4.156,.569,.687,-42.5,72.5],
  [18.4,-134,4.364,.279,.367,17.5,-132.5],
  [8.3,165.4,5.338,.420,.560,7.5,167.5]
 ];
 for(const [lat,lon,wtPct,sigmaWtPct,sigmaWithCorrectionWtPct,centerLat,centerLon] of sites){
  const r=iceContextAt(context,lat,lon);
  assert.equal(r.polar,null,'none of these sites belongs to the selected ice-related geologic units');
  assert.deepEqual(r.waterEquivalent,{wtPct,sigmaWtPct,sigmaWithCorrectionWtPct,centerLat,centerLon,cellDeg:5,smoothingDeg:10});
  assert.deepEqual(iceContextAt(context,lat,lon+360),r);
 }
});
test('angular wrapping, finite inputs, and zero/unknown remain distinct',()=>{
 assert.deepEqual(iceContextAt(context,0,-180),iceContextAt(context,0,180));
 assert.throws(()=>iceContextAt(context,91,0));
 assert.throws(()=>iceContextAt(context,0,NaN));
 assert.equal(iceContextAt(context,0,0).polar,null);
 assert(Object.values(ICE_UNITS).every(u=>Object.isFrozen(u)));
 const custom=structuredClone(raw);const reference=custom.water.values.findIndex(x=>x!==null);custom.water.values[reference]=[0,0,0];
 const z=parseIceContext(custom);const lat=90-(Math.floor(reference/72)+.5)*5,lon=-180+(reference%72+.5)*5;
 assert.equal(iceContextAt(z,lat,lon).waterEquivalent.wtPct,0);
 assert.notEqual(iceContextAt(z,lat,lon).waterEquivalent,null);
});
test('entry point fetches only the pinned local artifact, rejects partial and malformed data',async()=>{
 let url;
 const loaded=await loadIceContext(async u=>{url=u;return {ok:true,json:async()=>raw};});
 assert.equal(url,ICE_CONTEXT_PATH);assert.deepEqual(iceContextAt(loaded,8.3,165.4),iceContextAt(context,8.3,165.4));
 await assert.rejects(loadIceContext(async()=>({ok:false})),/Не удалось/);
 const broken=structuredClone(raw);broken.water.values[0]=[-1,-1,-1];assert.throws(()=>parseIceContext(broken));
 const broken2=structuredClone(raw);broken2.polar.rows[0]=[0,1441,1];assert.throws(()=>parseIceContext(broken2));
});
