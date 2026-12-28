import test from'node:test';import assert from'node:assert/strict';import fs from'node:fs';import{dirname,join}from'node:path';import{fileURLToPath}from'node:url';import{gunzipSync}from'node:zlib';
import{integral,reduce,normalized}from'./reduce.mjs';import{loadSeries,compare}from'./score.mjs';import{checkCase}from'./verify-kernel.mjs';
const here=dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(fs.existsSync),j=n=>JSON.parse(fs.existsSync(join(here,n))?fs.readFileSync(join(here,n)):gunzipSync(fs.readFileSync(join(here,n+'.gz'))));
test('exact certified PDS TPS labels distinguish solar longitude, local time, and two unrelated angles',()=>{
 const s=fs.readFileSync(join(here,'raw/example-tps.lbl'),'ascii');
 for(const [name,column]of [['SOLAR LONGITUDE',14],['LOCAL TRUE SOLAR TIME OF OCCULTATION',21],['SOLAR ZENITH ANGLE',22],['SUN-EARTH-SPACECRAFT ANGLE',23],['DSN ELEVATION ANGLE',24]]){
 const q=new RegExp('NAME\\s*=\\s*"'+name+'"\\s+COLUMN_NUMBER\\s*=\\s*'+column+'\\b');assert(q.test(s),name);
 }
 const a=j('selected.json');assert.equal(a.nChosen,69);assert.equal(a.eligibleStrata,35);
 assert(!a.selected.some(v=>['3135c15a.tps','5091l4ba.tps'].includes(v.id)));
 for(const v of a.selected)assert(v.lt>=0&&v.lt<24&&v.ls>=0&&v.ls<360);
});
test('mass-weighted exact affine profile and no artificial endpoints',()=>{
 const points=[[.1,120,1],[.5,200,2],[.9,280,3]];
 const a=integral(points,.5,1),b=integral(points,0,.5),c=integral(points,0,1);
 assert(Math.abs(a.meanK-240)<1e-12&&Math.abs(b.meanK-160)<1e-12&&Math.abs(c.meanK-200)<1e-12);
 assert(Math.abs(c.coverage-.8)<1e-12&&Math.abs(a.coverage-.8)<1e-12&&Math.abs(b.coverage-.8)<1e-12);
 assert.throws(()=>integral(points.slice().reverse(),.5,1));
});
test('deterministic raw TPS SHA and OCS headers across all 69, pressure coverage independent of fitted T',()=>{
 const stored=j('profiles.json'),actual=reduce();assert.deepEqual(actual,stored);
 assert.equal(actual.parsed,69);assert.equal(actual.eligible,64);
 assert.equal(actual.rejects.length,5);assert(actual.rejects.every(r=>r.why==='incomplete pressure support'));
 assert.equal(actual.coverageBy.topoRestricted,50);
 for(const r of actual.profiles.filter(r=>r.quality.coverage)){
 assert(r.layers.lower.coverage>=.8&&r.layers.upper.coverage>=.8&&r.layers.column.coverage>=.85);
 assert(Math.abs(r.layers.lower.integralK+r.layers.upper.integralK-r.layers.column.integralK)<1e-8);
 assert(r.layers.column.formalCoherentEnvelopeK>0);
 }
});
test('exact frozen Q11 same 64 profiles, corrected Q12 scoring from lossless model series',()=>{
 const raw=j('score-results.json'),p=find([join(here,'../../Q-11/carbon/modern-joint.csv.gz'),join(here,'../mars-live-q11/docs/research/Q-11/carbon/modern-joint.csv.gz')]);
 assert.equal(compare(loadSeries(p)).all.column.RMSE_K,raw.models.Q11.all.column.RMSE_K);
 const c=find([join(here,'../carbon/dustLow.csv.gz'),join(here,'../carbon/dustLow.csv'),join(here,'../mars-q12-carbon/dustLow.csv')]);
 assert.equal(compare(loadSeries(c)).all.upper.RMSE_K,raw.models.dustLow.all.upper.RMSE_K);
 assert(raw.models.Q11.all.upper.RMSE_K>20);
 for(const [k,v]of Object.entries(raw.models))if(k!=='Q11'){
 assert.equal(v.rows.length,64);assert(v.gate.allRMSEwithin20&&v.gate.degradeVsQ11NoMoreThan5&&!v.gate.fullScientificGo);}
 assert(raw.models.clearPhysical.all.upper.RMSE_K<raw.models.dustLow.all.upper.RMSE_K);
});
test('separate dual atmospheric storage, thermodynamic layers and external energy, source not invented',()=>{
 const d=checkCase({label:'short independent',days:60,pressure:198,phase:true,perturb:true,mode:'dust'});
 assert(d.maxEnergyResidualJm2<.1&&d.maxCumulativeResidualJm2<.1&&d.maxSpeciesResidualMbarEq<1e-8&&d.maxExternalSensibleResidualJm2<1e-4&&!d.negative);
 const r=j('kernel-results.json');assert.equal(r.tests.length,4);for(const d of r.tests){assert(d.maxEnergyResidualJm2<.1&&d.maxCumulativeResidualJm2<.1&&d.maxSpeciesResidualMbarEq<1e-8&&!d.negative);assert.equal(d.heatAfterDeclaredWindowJm2,0);}
});
test('Q11 erratum original output preserved, other physics untouched',async()=>{await import('./erratum/check.mjs');});

