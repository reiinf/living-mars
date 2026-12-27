import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {atlasPoint,atlasCoords,atlasCamera,atlasView,atlasZoom,atlasWidthKm,atlasScale,demValue,terrainProfile,validateAtlas} from '../src/regional-atlas.js';
import {SITES} from '../src/world.js';
import {heightAt} from '../src/elevation.js';
const path=p=>new URL('../assets/regional-atlas/'+p,import.meta.url),m=JSON.parse(fs.readFileSync(path('manifest.json')));
const near=(a,b,tol=1e-8)=>assert.ok(Math.abs(a-b)<tol,`${a} vs ${b}`);
const expected=[-4297.741554502356,-6043.11290555155,20269.85885078777];
const coarse=fs.readFileSync(new URL('../assets/mola-height.bin',import.meta.url));
test('real PDS/Viking assets, each site covered independently, offline digest, native source row windows and compact payload',()=>{
 assert.ok(validateAtlas(m));assert.equal(m.mola.sourcePixelsPerDegree,128);assert.equal(m.viking.sha1,'47824122f0d0ddb38743d756ad0af60673cdd5a7');
 let total=0;
 for(const a of m.sites){
  for(const [name,f] of Object.entries(a.files)){const b=fs.readFileSync(path(name));assert.equal(b.length,f.bytes);assert.equal(createHash('sha256').update(b).digest('hex'),f.sha256);total+=b.length;}
  assert.equal(a.products.reduce((n,p)=>n+p.sourceRows[1]-p.sourceRows[0],0),1024);
  for(const p of a.products){assert.equal(p.range[0],p.sourceRows[0]*23040);assert.equal(p.range[1],p.sourceRows[1]*23040-1);assert.equal(p.bytes,p.range[1]-p.range[0]+1);}
 }
 assert.ok(total<3_000_000);assert.equal(m.sites[1].products.length,2,'Hellas straddles native tile boundary');
});
test('native regional elevation agrees in sign/scale with old broad grid and real crater/canyon ranges, not identical stretched pixels',()=>{
 for(const [i,a] of m.sites.entries()){
  const b=fs.readFileSync(path(a.id+'-mola.bin')),view=new DataView(b.buffer,b.byteOffset,b.byteLength),g=Int16Array.from({length:a.gridSize**2},(_,n)=>view.getInt16(n*2,true)),p=atlasPoint(a.bounds,a.lat,a.lon);
  const c=atlasCoords(a.bounds,p);near(c.lat,a.lat);near(c.lon,a.lon);near(p.x,.5,.005);near(p.y,.5,.005);
  near(atlasWidthKm(a.bounds,{}),474.16,.5);near(atlasWidthKm(a.overviewBounds,{}),2200,1e-6);
  const val=demValue(g,a.gridSize,p);near(val,expected[i]);const h=heightAt(coarse,a.lat,a.lon);assert.ok(Math.abs(val-h)<1500);assert.notEqual(val,h);
  let min=Infinity,max=-Infinity;for(const x of g){min=Math.min(min,x);max=Math.max(max,x);}assert.deepEqual([min,max],a.rangeM);
  const line=terrainProfile(g,a.gridSize,atlasView({}),p.y);assert.equal(line.length,121);assert.ok(line.some(x=>x!==line[0]));
  assert.ok(a.sampleSpacingKm<1);assert.ok(a.overviewSpacingKm>1);assert.equal(demValue(g,a.gridSize,{x:1.001,y:0}),null);
 }
});
test('bounded cameras, cursor-anchored zoom and meaningful scale in real km; profile is read-only',()=>{
 let c=atlasCamera({zoom:88,x:2,y:-1});assert.deepEqual(c,{zoom:4,x:.875,y:.125});
 let old=atlasView({}),anchor={x:.41,y:.58},zoom=atlasView(atlasZoom(old,2,anchor));
 near(old.left+anchor.x*old.span,zoom.left+anchor.x*zoom.span);near(old.top+anchor.y*old.span,zoom.top+anchor.y*zoom.span);
 for(const width of [2200,474,237,118.5]){const r=atlasScale(width);assert.ok(r.fraction>.06&&r.fraction<=.27);near(r.km,r.fraction*width);}
 const grid=new Int16Array([0,10,20,30]);assert.equal(demValue(grid,2,{x:.5,y:.5}),15);
 assert.equal(terrainProfile(grid,2,atlasView({zoom:4,x:.125,y:.125}),.9).length,0);
 assert.deepEqual([...grid],[0,10,20,30]);
});

