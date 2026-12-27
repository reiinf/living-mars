// One-way mixing/area geometry upper bound, modern solid CO2 lab; NOT measured coverage.
// Positive model ice in a 5° belt does not generally mean complete spatial coverage.
import {readFileSync,writeFileSync} from 'node:fs';import {createHash} from 'node:crypto';import {gzipSync,gunzipSync} from 'node:zlib';import {fileURLToPath} from 'node:url';
import {orbit} from './water.mjs';
const sha='ceb65b1c94942ae7f235060700a328a156843657df39a4792075d66a2a76b570',packed=new URL('inputs/modern-cover.u16mask.gz',import.meta.url),digest=x=>createHash('sha256').update(x).digest('hex');
export function makeCover(csv){
 if(digest(csv)!==sha)throw Error('not frozen carbon bench');
 const r=csv.toString().trim().split(/\r?\n/).slice(1).map(l=>l.split(',').map(Number));if(r.length!==687)throw Error('not year');
 const out=Buffer.alloc(r.length*7);r.forEach((v,i)=>{if(v.length!==38||v.some(x=>!Number.isFinite(x)||x<0))throw Error('invalid CSV');
 out.writeUInt16LE(Math.round(v[1]*100),7*i);v.slice(2).forEach((m,j)=>{if(m>0)out[7*i+2+(j>>3)]|=1<<(j%8);});});
 return out;
}
if(process.argv[1]===fileURLToPath(import.meta.url)&&process.argv[2])writeFileSync(packed,gzipSync(makeCover(readFileSync(process.argv[2]))));
const rad=Math.PI/180,strip=(a,b)=>Math.sin(rad*b)-Math.sin(rad*a);
export function useCover(){
 const raw=gunzipSync(readFileSync(packed));if(raw.length!==687*7)throw Error('invalid mask');
 const row=Array.from({length:687},(_,i)=>({ls:raw.readUInt16LE(7*i)*.01,i})).sort((a,b)=>a.ls-b.ls);
 const w=Array.from({length:36},(_,j)=>strip(-90+5*j,-85+5*j));
 return mid=>{
  const ls=orbit(mid).ls;let best=null,dd=Infinity;for(const it of row){const d=Math.abs(ls-it.ls),d0=Math.min(d,360-d);if(d0<dd){best=it.i;dd=d0;}}
  const hit=j=>(raw[7*best+2+(j>>3)]>>(j%8))&1,idx=lat=>Math.max(0,Math.min(35,Math.floor((lat+90)/5)));
  return (c,v)=>{
   if(v.kind==='south-CO2-thermostat')return 0; // deposited H2O lies on perennial CO2
   if(v.kind!=='ground')return hit(idx(v.lat));
   let a=0;for(let j=(c.lo+90)/5;j<(c.hi+90)/5;j++)a+=hit(j)*w[j]*c.A/strip(c.lo,c.hi);
   // Remove the dedicated source/cold patches from the belt to avoid counting their area twice.
   for(const p of c.parts)if(p.kind!=='ground')a-=hit(idx(p.lat))*p.A;
   return Math.min(1,Math.max(0,a/v.A));
  };
 };
}
