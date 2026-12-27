// Compare without tuning to the published longitude-averaged ESA/PFS 5° × 5° product.
// See Sindoni et al. 2011 sect. 4.1: normalized to 6.1 mbar; never convert this archive straight to global kg.
import {readFile,writeFile} from 'node:fs/promises';import {createHash} from 'node:crypto';
import {C,genesis,orbit,step,measure} from './water.mjs';import {useCover} from './cover.mjs';
const a=process.argv.slice(2),file=a.find(s=>!s.startsWith('--'))??new URL('inputs/h2o_ls_lat.tab',import.meta.url);
const bytes=await readFile(file),hash=createHash('sha256').update(bytes).digest('hex');
if(hash!=='a6513ca27377ecbd842bd78a4c82cec120a0e6ccc96cafb614997ebb35ea87c5')throw Error('wrong observation product');
const mat=bytes.toString().trim().split(/\r?\n/).map(x=>x.trim().split(/\s+/).map(Number));
if(mat.length!==36||mat.some(r=>r.length!==72||r.some(x=>!Number.isFinite(x)||x<0)))throw Error('PDS grid mismatch');
const rad=Math.PI/180,ls=Array.from({length:72},(_,k)=>5*k+2.5);
const wt=(lo,hi)=>Math.sin(hi*rad)-Math.sin(lo*rad);const {cells}=genesis();
const fields=cells.map((c)=>ls.map((x,k)=>{
 let sum=0,w=0;for(let j=(c.lo+90)/5;j<(c.hi+90)/5;j++){
 const z=mat[j][k];if(z===0)continue;const a=wt(-90+j*5,-85+j*5);sum+=a*z;w+=a;
 }return w/wt(c.lo,c.hi)>=.70?sum/w:null;
}));
function score(model){
 let ss=0,bs=0,nn=0,sw=0;const poles=[];
 fields.forEach((v,i)=>{const a=cells[i].A;let mo=0,om=0,lm=null,lo=null;let count=0;
   v.forEach((obs,k)=>{if(obs===null)return;const m=model[i][k];
     ss+=(obs-m)**2*a;bs+=(obs-10*610/636)**2*a;sw+=a;nn++;count++;
     if(obs>om){om=obs;lo=ls[k];}if(m>mo){mo=m;lm=ls[k];}});
   if(i===0||i===fields.length-1)poles.push({band:[cells[i].lo,cells[i].hi],coveredBins:count,observedPeakPrUm:om,modelPeakPrUm:mo,observedPeakLs:lo,modelPeakLs:lm});
 });return {pairCount:nn,areaEqualLsWeightedRmsePrUm:Math.sqrt(ss/sw),constantBaselineRmsePrUm:Math.sqrt(bs/sw),poles};
}
const s=genesis(),r={},mask=a.includes('--cover')?useCover():null;let largestClosureKg=0;for(let y=1;y<=20;y++){
 const acc=cells.map(()=>ls.map(()=>0)),n=ls.map(()=>0);
 for(let d=0;d<C.year;d++){
   step(s,1,mask?{cover:mask(s.age+.5)}:{});largestClosureKg=Math.max(largestClosureKg,Math.abs(measure(s).mobileErrorKg));const k=Math.floor(orbit(s.age).ls/5);n[k]++;
   s.cells.forEach((c,j)=>{const w=c.air/c.A;acc[j][k]+=1000*w*610/(636+C.g*w);});
 }
 if([1,3,20].includes(y))r[y]=score(acc.map(v=>v.map((q,k)=>q/n[k])));
}
const result={source:'MEX-M-PFS-5-DDR-MAPS-V1.0/H2O_LS_LAT.TAB',sha256:hash,
  zeroGridCells:mat.flat().filter(x=>x===0).length,positiveGridCells:mat.flat().filter(x=>x>0).length,
  normalization:'PFS 6.1 mbar, predicted tracer scaled by 610 Pa / local total pressure, fixed 636 Pa dry, no actual topography in the zonal model',
  selection:'positive reported retrievals only, coverage >= 70% sine-latitude area in a band, equal Ls-bin, area-weighted RMSE; not a measured total mass',
  scenarios:r};
if(mask)Object.assign(result,{cover:'Upper bound: extrapolates any positive 5-degree MODEL seasonal CO2 mass to complete areal coverage; explicit water already deposited on top is still exposed. No new heat budget. Not an observation, not the live world.',maxClosureErrorKg:largestClosureKg});
if(a.includes('--write'))await writeFile(new URL(mask?'heldout-mask.json':'heldout-pfs.json',import.meta.url),JSON.stringify(result,null,2)+'\n');else process.stdout.write(JSON.stringify(result,null,2)+'\n');
