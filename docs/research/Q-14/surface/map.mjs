// Coarse author-figure numerical statistics ONLY, not native OMEGA pixels.
import fs from 'node:fs';import {gunzipSync} from 'node:zlib';import crypto from 'node:crypto';
const file=new URL('./coarse-derived.json.gz',import.meta.url),raw=gunzipSync(fs.readFileSync(file));
export const dataSHA=crypto.createHash('sha256').update(raw).digest('hex');if(dataSHA!=='64f7aab271c7c59d5a35847cebe396566a8908e988aa22c6cddb35096e4b8e71')throw Error('surface derived data differs');
export const atlas=JSON.parse(raw);
const unit=x=>Number.isFinite(x)&&x>=0&&x<=1,clip=x=>Math.max(0,Math.min(1,x));
export function bareSurface({lat,lonEast=null,map='fig3Composite',minCoverage=.7}={}){
 if(!Number.isFinite(lat)||lat< -90||lat>90||(lonEast!=null&&!Number.isFinite(lonEast))||!unit(minCoverage)||!atlas.maps[map])throw RangeError('surface lookup');
 const polar=lat< -60||lat>=60;if(polar)return{known:false,coverage:0,value:null,estimate:null,conditionalRange:null,reason:'outside nonpolar figure; no inferred bare albedo'};
 const ix=Math.floor((lat+60)/5),j=lonEast==null?null:Math.floor(((lonEast%360)+360)%360/30),m=atlas.maps[map],b=j===null?m.bands[ix]:m.bins[ix*12+j],s=b.stats.main;
 const known=s.coverage>=minCoverage&&s.mean!==null;
 let conditionalRange=null;
 if(known){const xx=Object.values(b.stats).filter(x=>x.mean!==null&&x.coverage>=minCoverage).map(x=>x.mean);const lo=Math.min(s.mean,...xx),hi=Math.max(s.mean,...xx);
   // Conservative *sensitivity*, not confidence interval: source radiometry 10%,
   // possible aerosol correction error 15%, plus >=0.005 digitization. Spatial
   // heterogeneity SD reported separately. Unknown fraction remains unknown.
   conditionalRange=[clip(lo*.75-.005),clip(hi*1.25+.005)];}
 return {known,coverage:clip(s.coverage),value:known?s.mean:null,estimate:s.mean,spatialSD:s.spatialSD,conditionalRange,
  latMin:b.latMin,latMax:b.latMax,lonMinEast:b.lonMinEast??null,lonMaxEast:b.lonMaxEast??null,
  reason:known?'coarse author-figure A45-like estimate, not exact site spectrum':'insufficient valid figure pixels'};
}
// Explicitly labelled conditional mixture for zonal-only model; never exposes unknown
// polar values as observed. Caller chooses fallback deliberately, no default.
export function bandSensitivity({lat,map='fig3Composite',unknownFallback}={}){
 if(!unit(unknownFallback))throw RangeError('explicit conditional missing-area albedo required');
 const r=bareSurface({lat,map});return{...r,unknownFallback,conditionalBare:r.known?r.coverage*r.value+(1-r.coverage)*unknownFallback:unknownFallback};
}
