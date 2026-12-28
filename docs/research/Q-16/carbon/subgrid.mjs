import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {project,rowsFrom,sourceSHA} from './mass.mjs';import {Q11} from './solver.mjs';
const {canonicalQ}=await import(pathToFileURL(path.join(project,'docs/research/Q-11/carbon/run.mjs')).href),{mesh,tf,pp,parts}=Q11;
const mola=fs.readFileSync(path.join(project,'assets/mola-height.bin')),bands=mesh(mola,36),rows=rowsFrom(),R=Math.PI/180,H=10300,pOther=parts(canonicalQ).b;
const near=ls=>rows.reduce((a,b)=>Math.abs(a[1]-ls)<Math.abs(b[1]-ls)?a:b);
const wmean=(a,fn)=>a.reduce((z,x)=>z+x.w*fn(x),0)/a.reduce((z,x)=>z+x.w,0);
function wquant(a,fn,q){const v=a.map(x=>[fn(x),x.w]).sort((a,b)=>a[0]-b[0]),sum=v.reduce((z,x)=>z+x[1],0);let n=0;for(const [x,w] of v){n+=w;if(n>=q*sum)return x;}return v.at(-1)[0];}
const edgeExamples=[20,50,80,85,90,120,145,160].map(ls=>{const r=near(ls);return {ls:modelLs(r),thresholds:[0,1,10,50].map(th=>{let lat=90;for(let i=0;i<18;i++)if(r[6+i*4]>th)lat=Math.min(lat,Math.abs(bands[i].lat));return{thresholdKgM2:th,southernmostEquatorwardCenterDegreesSouth:lat};})};});
function modelLs(r){return r[1];}
const targets=bands.filter(b=>b.lo>=-60&&b.hi<=-50).map(g=>{
 const pix=[],sectors=Array.from({length:12},()=>[]);
 for(let y=(90-g.hi)*2;y<(90-g.lo)*2;y++){
  const lat=90-(y+.5)/2,w=Math.cos(lat*R);
  for(let x=0;x<720;x++){const z=125*mola[y*720+x]-10000,lp=Math.exp(-z/H),v={z,lp,w};pix.push(v);sectors[Math.floor(x/60)].push(v);}
 }
 const norm=wmean(pix,p=>p.lp);
 const conditions=[85,160].map(ls=>{
  const r=near(ls),P=r[2],pc=pp({...canonicalQ,co2:P-pOther}),ref=pc*g.pFactor,tfRef=tf(ref);
  const local=z=>tf(ref*z.lp/norm)-tfRef,sector=sectors.map((a,i)=>({longitudeEast:[-180+30*i,-180+30*(i+1)],latitude:[g.lo,g.hi],zMeanM:wmean(a,z=>z.z),pFactorRelative:wmean(a,z=>z.lp)/norm,pCO2MbarAtSeaLevelModel:pc,pCO2MbarLocalMean:ref*wmean(a,z=>z.lp)/norm,tfSectorK:tf(ref*wmean(a,z=>z.lp)/norm),deltaTfFromBandK:tf(ref*wmean(a,z=>z.lp)/norm)-tfRef,pixelTemperatureSpreadK:[wquant(a,local,.1),wquant(a,local,.9)]}));
  return {ls:r[1],referenceBandpCO2Mbar:ref,referenceBandTfK:tfRef,localPixelTfDeltaRange:[Math.min(...pix.map(local)),Math.max(...pix.map(local))],localPixelTfDeltaP10P90:[wquant(pix,local,.1),wquant(pix,local,.9)],sectorTfDeltaRange:[Math.min(...sector.map(x=>x.deltaTfFromBandK)),Math.max(...sector.map(x=>x.deltaTfFromBandK))],meanSectorPressureRelative:sector.reduce((z,v)=>z+v.pFactorRelative,0)/12,sector};
 });
 return {lat:g.lat,latitude:[g.lo,g.hi],zonalMeanAltitude:g.z,zP10P90M:[wquant(pix,z=>z.z,.1),wquant(pix,z=>z.z,.9)],zRangeM:[Math.min(...pix.map(x=>x.z)),Math.max(...pix.map(x=>x.z))],pressureRelativeP10P90:[wquant(pix,z=>z.lp/norm,.1),wquant(pix,z=>z.lp/norm,.9)],conditions};
});
console.log(JSON.stringify({sourceSeriesSHA:sourceSHA,molaSHA:createHash('sha256').update(mola).digest('hex'),method:'Existing actual MOLA grid 0.5° by 0.5°, per-pixel z from Q11 byte encoding. Hydrostatic sensitivity using existing Q15 scale height 10300m, normalized within 5° belt to preserve that belt total pressure exactly. No temperature, energy or mass phase update. Longitudes sectors 30° in raster order, −180..180° east following documented MOLA rearrangement; sector values not observed frost coverage or pressure measurements; future local diurnal/subcolumn experiment only.',reference:'Giuranna et al 2008 DOI 10.1016/j.icarus.2008.05.019 PFS local maximum southern cap edge down to 40°S at Ls80–90, longitudinal topography and snowfall/direct vapor deposition contrasts. Thermal local edge in observation is NOT zonal model any-frost threshold; use as qualitative geometry check.',edgeExamples,targets},null,2));
