/* Frozen-state comparison only. No mass/thermal timestep is taken. */
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {broadbandOpacity,rollup,inferSurface,regional,surfaceOptics,veneer,dataSha} from './ice.mjs';
const expected='e510fb0ce803fb3ab4eebd3ff3b2bf8088f8539153a92fb51815d4fcb318e63b';
const read=URL=>JSON.parse(fs.readFileSync(URL,'utf8'));
const input=new URL('./inputs/q13-frames.json',import.meta.url),rads=Math.PI/180;
// MARCI primary optical cap-edge approximation (2019), not thermal CO₂.
const targets=[{ls:0,cap:60},{ls:15,cap:62.5},{ls:30,cap:65.9},{ls:45,cap:69},{ls:60,cap:72.5},{ls:75,cap:77.5},{ls:80,cap:78.6}];
const dist=(a,b)=>Math.abs((a-b+540)%360-180);
if(process.argv[2]==='--prepare'){
 const raw=fs.readFileSync(process.argv[3]),sha=createHash('sha256').update(raw).digest('hex');if(sha!==expected)throw Error('wrong Q13 source');
 const [head,...rows]=raw.toString().trim().split(/\r?\n/).map(x=>x.split(',')),a=rows.map(r=>r.map(Number));
 const frames=targets.map(({ls,cap})=>{
  const row=a.reduce((q,r)=>dist(r[1],ls)<dist(q[1],ls)?r:q);
  return {targetLs:ls,opticalEdgeDeg:cap,sourceDay:row[0],sourceLs:row[1],sourcePdryMbar:row[2],north:Array.from({length:18},(_,i)=>{
   const lo=i*5,hi=lo+5;return {lo,hi,m:row[head.indexOf(`CO2iceKgM2_${lo}_${hi}`)],t:row[head.indexOf(`groundK_${lo}_${hi}`)]};})};
 });
 fs.writeFileSync(input,JSON.stringify({sourceSHA:sha,sourceRows:rows.length,frames},null,2)+'\n');
 process.exit(0);
}
const frames=read(input);if(frames.sourceSHA!==expected)throw Error('incorrect source provenance');
const mid=a=>.5*(a.lo+a.hi),weight=a=>(Math.sin(a.hi*rads)-Math.sin(a.lo*rads))/2;
function eqLat(a){return Math.asin(Math.max(-1,Math.min(1,1-2*a)))/rads;}
const cap=frames.frames.map(f=>{
 const old= a=>a.m/(1+a.m),state=a=>({lat:mid(a),CO2iceKgM2:a.m,bareAlbedo:mid(a)>=60?.2:.23,frostAlbedo:.39,iceEmissivity:.84});
 const geom=a=>a.m>0?1:0,thick=a=>Math.min(1,a.m/(910*1.5));
 const A=fn=>f.north.reduce((sum,a)=>sum+weight(a)*fn(a),0);
 return {targetLs:f.targetLs,sourceLs:f.sourceLs,sourceDay:f.sourceDay,opticalObservedDeg:f.opticalEdgeDeg,
  comparison:f.targetLs<45?'early optical proxy (not thermal validation)':'H2O optical veneer ambiguity; do not score as CO2',
  icePresentUniformDeg:eqLat(A(geom)),q13OpticalWeightDeg:eqLat(A(old)),mieUniformOpticalWeightDeg:eqLat(A(a=>surfaceOptics(state(a),{kind:'thinUniform'}).frostFraction)),
  thickPatchHypotheticalDeg:eqLat(A(thick)),northIceKgM2Planet:A(a=>a.m)};
});
const granular=[];
for(const r of [46,100,1000])for(const qd of [0,1e-6,1e-5])granular.push({id:'co2',r,qd,opacities:broadbandOpacity('co2',r,qd),...rollup({r,meanKg:200,qd,bare:.2,mu:.5})});
const geometry=[1,.25,100/(910*1.5)].map(fGeo=>rollup({id:'co2',r:1000,meanKg:100,fGeo,qd:1e-5,bare:.2,mu:.5}));
const atmosphere=Object.entries(regional).map(([hem,p])=>({hem,Atoa:p.Atoa,eps32:p.eps32,epsBol:p.epsBol,surfaceProxy:[.2,.3,.5,1].map(mu=>({mu,A:inferSurface(p.Atoa,{...p,mu})}))}));
const water4=broadbandOpacity('h2o',4),s=3/(4*917*4e-6),crossCheck={rUm:4,qext:water4.ext/s,omega:1-water4.abs/water4.ext,g:1-water4.back/(water4.ext-water4.abs),independentHinsonWilson:{qext:2.5,omega:.98,g:.8},notSameSpectralWeight:true};
const film=[0,.01,.0917].map(x=>({openingExternalWaterKgM2:x,...veneer({h2oMassKgM2:x,co2MassKgM2:0})}));
console.log(JSON.stringify({version:'Q14 ice-only frozen-state sensitivity',sourceSHA:frames.sourceSHA,mieDataSHA:dataSha,cap,granular,geometry,atmosphere,crossCheck,film},null,2));
