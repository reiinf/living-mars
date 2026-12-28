// Q15 MCS source-derived pressure-coordinate optical fractions, only limited samples.
import fs from 'node:fs';import crypto from 'node:crypto';import {gunzipSync} from 'node:zlib';
const raw=gunzipSync(fs.readFileSync(new URL('./vertical-observed.json.gz',import.meta.url)));
export const dataSHA=crypto.createHash('sha256').update(raw).digest('hex');
if(dataSHA!=='750d41e91c9d48d3f83bd22cc8bab8847280535f1949027667e27cbd93f03347')throw Error('MCS vertical aggregate SHA differs');
export const data=JSON.parse(raw);
const sum=a=>a.reduce((p,q)=>p+q,0);
export function pressureBins(weights12,cuts=[1,.5,0]){
 if(!Array.isArray(weights12)||weights12.length!==12||weights12.some(a=>!Number.isFinite(a)||a<0)||Math.abs(sum(weights12)-1)>1e-8)throw RangeError('normalized 12 pressure fractions required');
 if(cuts.length<2||Math.abs(cuts[0]-1)>1e-12||Math.abs(cuts.at(-1))>1e-12||cuts.some((x,i)=>!Number.isFinite(x)||x<0||x>1||Math.abs(x*12-Math.round(x*12))>1e-8||(i&&cuts[i-1]<=x)))throw RangeError('descending cuts at measured aggregate boundaries in multiples of 1/12 only');
 const n=cuts.map(x=>Math.round((1-x)*12)),z=n.slice(1).map((b,i)=>sum(weights12.slice(n[i],b))),tot=sum(z);return z.map(x=>x/tot);
}
function rangeDist(x,a,b){let d=Infinity;for(const shift of [-360,0,360]){const u=x+shift;d=Math.min(d,u<a?a-u:u>b?u-b:0)}return d}
export function dustWeights({lat,ls,my=32,node='afternoon',kind='strict',maxLsGap=0,cuts=[1,.5,0]}={}){
 if(!Number.isFinite(lat)||lat< -90||lat>90||!Number.isFinite(ls)||!([32,33].includes(my))||!['earlyAM','afternoon'].includes(node)||!['strict','conditional'].includes(kind)||!Number.isFinite(maxLsGap)||maxLsGap<0||maxLsGap>5)throw RangeError('specific MCS sample lookup; max gap 0..5 deg');
 ls=((ls%360)+360)%360;const band=Math.min(5,Math.floor((lat+90)/30));
 const dates=Object.entries(data.dates).filter(([k,v])=>v.my===my).map(([k,v])=>({date:k,...v,distance:rangeDist(ls,v.startLs,v.stopLs)})).sort((a,b)=>a.distance-b.distance);
 const z=dates[0];if(z.distance>maxLsGap)return {known:false,weights:null,reason:'outside observed sampled Ls window; no seasonal interpolation',closest:z};
 const r=data.weightsBySeasonLatNode.find(x=>x.my===my&&x.season===z.season&&x.latMin===-90+band*30&&x.localClockNode===node);
 if(!r?.[kind+'Usable'])return {known:false,weights:null,reason:'insufficient supported occupied cells for pressure-profile estimate',date:z,latBand:[-90+band*30,-60+band*30],node,kind};
 const s=r[kind];return {known:true,weights:pressureBins(s.weights12,cuts),weightsExt0:pressureBins(s.weights12Ext0,cuts),weightsExt2:pressureBins(s.weights12Ext2,cuts),
   kind,condition:'relative optical extinction shape at 21.6μm; fixed total tau & height-independent spectral conversion, MCS bottom extension assumed. Not dust mass, not daily climatology.',date:z,latBand:[r.latMin,r.latMax],node,n:s.n,cells:s.cells,medianExtrapolated:s.missingPerCell.median,lowerSensitivity:[s.areaConditional.lo,s.areaConditional.hi]};
}
// Explicit overall *sample-weighted* sensitivity, not a fully observed global map.
export function sampleSensitivity({my=32,kind='strict',cuts=[1,.5,0]}={}){
 if(![32,33].includes(my)||!['conditional','strict'].includes(kind))throw RangeError('sample');
 const s=data.groups[my][kind];
 return {weights:pressureBins(s.weights12,cuts),weightsExt0:pressureBins(s.weights12Ext0,cuts),weightsExt2:pressureBins(s.weights12Ext2,cuts),my,kind,n:s.n,cells:s.cells,medianExtrapolated:s.missingPerCell.median,
 condition:'SPATIALLY INCOMPLETE sampled MCS profile-shape sensitivity only; not a global map. No extra total dust.'};
}
