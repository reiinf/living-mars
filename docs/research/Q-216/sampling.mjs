import {pathToFileURL} from 'node:url';
import assert from 'node:assert/strict';
import path from 'node:path';
import fs from 'node:fs';
const stage=path.resolve(process.argv[2]),out=process.argv[3],g=await import(pathToFileURL(path.join(stage,'src/globe.js'))),d=await import(pathToFileURL(path.join(stage,'src/detail-lod.js')));
let state=0x5EED,checks=0;const rand=()=>((state=(Math.imul(state,1664525)+1013904223)>>>0)/4294967296);
const eq=(a,b)=>{assert.deepEqual(a,b);checks++};const report=[];
for(const fine of [false,true]){const n=fine?32:8,W=fine?12288:6144,H=fine?6144:3072,S=1536,tiles=Array.from({length:n},(_,i)=>{if(i%7===3)return null;const t=new Uint8Array(S*S);for(let p=0;p<t.length;p++)t[p]=(Math.imul(p,17)^(p>>>7)^(i*31))&255;return t});
 let sampled=0;const compare=(u,v)=>{const a=fine?new Uint32Array(n):new Uint8Array(n),b=new a.constructor(n);const old=fine?d.sampleDetailLevel(tiles,a,u,v):g.sampleRelief(tiles,a,u,v),val=g.fastRelief(tiles,b,u,v,fine);eq(old,val);eq(a,b);sampled++};
 for(let k=0;k<20000;k++)compare(rand(),rand());
 for(let x=0;x<=W;x+=S)for(let y=0;y<=H;y+=S)for(const ex of [-1,-.999,.001,.999,1])for(const ey of [-1,-.999,.001,.999,1]){const u=(x+ex+W)%W/W,v=Math.max(0,Math.min(1,(y+ey)/H));compare(u,v)}
 for(const u of [0,Number.MIN_VALUE,Number.EPSILON/2,1-Number.EPSILON,1-Number.EPSILON/2])for(const v of [0,Number.MIN_VALUE,.5,1-Number.EPSILON,1])compare(u,v);
 report.push({fine,sampled,missingTiles:tiles.filter(t=>!t).length});
}
// Floating longitude range: baseline modulo vs exact two conditional subtractions.
for(let k=0;k<200000;k++){const mw=1440,stored=Math.fround(rand()*mw),offset=(rand()+.5)*mw,t=stored+offset;let got=t;if(got>=mw)got-=mw;if(got>=mw)got-=mw;eq(got,t%mw)}
const proof={checks,report,status:'PASS'};console.log(JSON.stringify(proof));if(out)fs.writeFileSync(out,JSON.stringify(proof,null,2)+'\n');
