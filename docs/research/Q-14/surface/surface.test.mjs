import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import {gunzipSync} from 'node:zlib';import {bareSurface,bandSensitivity,atlas,dataSHA} from './map.mjs';
const eps=(a,b,tol=1e-10)=>assert(Math.abs(a-b)<tol,`${a} != ${b}`),sum=a=>a.reduce((p,q)=>p+q,0);
test('anchored coarse figure data, calibrated legend and explicit missing',()=>{
 assert.equal(dataSHA,'64f7aab271c7c59d5a35847cebe396566a8908e988aa22c6cddb35096e4b8e71');
 const m=atlas.maps.fig3Composite;assert.equal(m.bins.length,24*12);assert.equal(m.bands.length,24);assert(m.meta.legendRMSE<.001);assert(m.meta.legendMaxAbs<.0031);
 assert(m.coveredRegionArea.main.coverage<m.meta.sourceReportedCoverageWithin60N60S);assert(m.coveredRegionArea.main.coverage>.97);eps(m.coveredRegionArea.main.mean,.22437316462658127);
 assert(atlas.maps.fig9PreGDS.coveredRegionArea.main.coverage<.7);assert(atlas.maps.fig9PreGDS.coveredRegionArea.main.coverage<atlas.maps.fig9PreGDS.meta.sourceReportedCoverageWithin60N60S);
});
test('area exact partition, missing not counted, cell aggregation recovers zonal and region area',()=>{
 for(const m of Object.values(atlas.maps)){
  eps(sum(m.bins.map(b=>b.areaSteradian)),4*Math.PI*Math.sin(Math.PI/3));
  for(let i=0;i<24;i++)for(const mode of Object.keys(m.bands[i].stats)){
    const b=m.bands[i],rs=m.bins.slice(i*12,i*12+12),w=rs.map(c=>c.areaSteradian*c.stats[mode].coverage),den=sum(w);eps(b.stats[mode].coverage,den/b.areaSteradian);
    if(den>0)eps(b.stats[mode].mean,sum(rs.map((c,j)=>(c.stats[mode].mean??0)*w[j]))/den);
  }
  eps(m.globalArea.main.coverage,m.coveredRegionArea.main.coverage*Math.sin(Math.PI/3));
 }
});
test('sun weighting is bounded and distinguishes seasonal/area weighting',()=>{
 const m=atlas.maps.fig3Composite,s=m.annualInsolationWeighted.main;
 eps(s.mean,.22781596389226674);eps(s.coverage,.8943490523008094);assert(s.coverage<=1&&s.coverage>m.globalArea.main.coverage);
 assert(m.seasonInsolationWeighted[0].stats.main.mean>m.seasonInsolationWeighted[2].stats.main.mean);
 assert(Math.abs(m.coveredRegionArea.strict.mean-m.coveredRegionArea.permissive.mean)<.003);
});
test('explicit geometry conversion and null polar values, no nearest fallback',()=>{
 assert.equal(bareSurface({lat:60}).value,null);assert.equal(bareSurface({lat:-70,lonEast:0}).value,null);assert.equal(bareSurface({lat:90}).known,false);
 assert.deepEqual(bareSurface({lat:-13.9,lonEast:-58.6}),bareSurface({lat:-13.9,lonEast:301.4}));
 assert.throws(()=>bareSurface({lat:91}),RangeError);assert.throws(()=>bandSensitivity({lat:0}),RangeError);
 const a=bareSurface({lat:-13.9,lonEast:301.4});eps(a.value,.14484442784549853);assert(a.coverage<=1&&a.known);
 const b=bareSurface({lat:-42.4,lonEast:70.5});eps(b.value,.2531806525036424);
 const c=bareSurface({lat:18.4,lonEast:226});eps(c.value,.3187182210376674);
});
test('source error only independent conditional bounds, no fitted albedo',()=>{
 for(let lat=-57.5;lat<=57.5;lat+=5)for(let lon=15;lon<360;lon+=30){const r=bareSurface({lat,lonEast:lon});assert(r.coverage>=0&&r.coverage<=1);if(r.known){assert(r.conditionalRange[0]>=0&&r.value>=r.conditionalRange[0]&&r.value<=r.conditionalRange[1]&&r.conditionalRange[1]<=1);}else assert.equal(r.value,null);}
 const r=bandSensitivity({lat:77.5,unknownFallback:.25});assert.equal(r.conditionalBare,.25);assert.equal(r.value,null);assert(!r.known);
});
test('frost fixture finite nonnegative 687 last-year previous-step source values',()=>{
 const m=JSON.parse(gunzipSync(fs.readFileSync(new URL('./frozen-frost.json.gz',import.meta.url))));assert.equal(m.sourceSeriesSHA256,'ac7d1f10a09fd2ee8982f5541eb57e362e4687099e84582ae09fe49392231be6');assert.equal(m.rows.length,687);
 for(const a of m.rows){assert.equal(a.length,37);for(const q of a)assert(Number.isFinite(q)&&q>=0);assert(a[0]<360);}
});
