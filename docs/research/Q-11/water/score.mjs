import {readFileSync} from 'node:fs';import {createHash} from 'node:crypto';
const rad=Math.PI/180,strip=(lo,hi)=>Math.sin(hi*rad)-Math.sin(lo*rad),ls=Array.from({length:72},(_,k)=>5*k+2.5);
export const observationSha='a6513ca27377ecbd842bd78a4c82cec120a0e6ccc96cafb614997ebb35ea87c5';
export function observations(bands,file){
 const bytes=readFileSync(file);if(createHash('sha256').update(bytes).digest('hex')!==observationSha)throw Error('wrong PFS table');
 const mat=bytes.toString().trim().split(/\r?\n/).map(x=>x.trim().split(/\s+/).map(Number));
 return bands.map(c=>ls.map((x,k)=>{let sum=0,w=0;for(let j=(c.lo+90)/5;j<(c.hi+90)/5;j++){const v=mat[j][k];if(v<=0)continue;const a=strip(-90+5*j,-85+5*j);sum+=v*a;w+=a;}return w/strip(c.lo,c.hi)>=.70?sum/w:null;}));
}
export function scorePfs(model,bands,fields){
 let ss=0,bs=0,nn=0,sw=0;const poles=[];
 fields.forEach((v,i)=>{const a=strip(bands[i].lo,bands[i].hi);let mo=0,om=0,lm=null,lo=null,count=0;
 v.forEach((obs,k)=>{if(obs===null)return;const m=model[i][k];if(!Number.isFinite(m))throw Error('model coverage');
 ss+=(obs-m)**2*a;bs+=(obs-10*610/636)**2*a;sw+=a;nn++;count++;if(obs>om){om=obs;lo=ls[k];}if(m>mo){mo=m;lm=ls[k];}});
 if(i===0||i===fields.length-1)poles.push({band:[bands[i].lo,bands[i].hi],coveredBins:count,observedPeakPrUm:om,modelPeakPrUm:mo,observedPeakLs:lo,modelPeakLs:lm});});
 return {pairCount:nn,areaEqualLsWeightedRmsePrUm:Math.sqrt(ss/sw),constantBaselineRmsePrUm:Math.sqrt(bs/sw),poles};
}
export function reducer(bands,aggregate){ // 36 five-degree model belts -> same six Q10 belts/coverage
 const out=Array.from({length:aggregate.length},()=>Array(72).fill(0));
 aggregate.forEach((target,i)=>{const w=strip(target.lo,target.hi);
  for(let j=0;j<bands.length;j++){const a=strip(Math.max(target.lo,bands[j].lo),Math.min(target.hi,bands[j].hi));if(a<=0)continue;
   for(let k=0;k<72;k++)out[i][k]+=bands[j].data[k]*a/w;}});
 return out;
}
