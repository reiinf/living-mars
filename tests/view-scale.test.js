import test from 'node:test';
import assert from 'node:assert/strict';
import {scaleBarFor} from '../src/view-scale.js';
test('scale bars retain central projected distance at all plausible image magnifications',()=>{
 for(const kmPerPixel of [20,1.3,.28,.009,.0001]){
  const bar=scaleBarFor(kmPerPixel);assert(bar.pixels>=50&&bar.pixels<=140);
  assert(Math.abs(bar.pixels*kmPerPixel/bar.distanceKm-1)<1e-12);
  assert.match(bar.label,/(км|м)$/);
 }
 assert.equal(scaleBarFor(.002).label,'200 м');assert.equal(scaleBarFor(NaN),null);assert.equal(scaleBarFor(0),null);assert.equal(scaleBarFor(-1),null);
});
