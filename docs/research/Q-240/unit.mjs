import assert from'node:assert/strict';import {pathToFileURL}from'node:url';import path from'node:path';
const [base,cand]=process.argv.slice(2),a=await import(pathToFileURL(path.join(base,'globe.js'))),b=await import(pathToFileURL(path.join(cand,'globe.js')));
const S=1536,clamp=(v,l,h)=>Math.max(l,Math.min(h,v)),coarse=[],fine=[];
for(let j=0;j<40;j++){const v=new Uint8Array(S*S);for(let i=0;i<v.length;i++)v[i]=(i*37+(i>>>8)*j+j*11)&255;(j<8?coarse:fine).push(v);}
let seed=123456789;const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32;};
const coords=[];for(let i=0;i<200000;i++)coords.push([rnd(),Math.fround(rnd()*1.04-.02)]);
for(const N of [6144,12288])for(let x=0;x<=N;x+=S)for(const e of [-1e-10,-Number.EPSILON,0,Number.EPSILON,1e-10])for(const v of [-.01,0,1e-10,.125,.25,.5,.75,.999999999,1,1.01]){
 const u=x/N+e;if(u>=0&&u<1)coords.push([u,v]);
}
for(const N of [3072,6144])for(let y=0;y<=N;y+=S)for(const e of [-1e-10,-Number.EPSILON,0,Number.EPSILON,1e-10])for(const u of [0,.001,.125,.25,.499999999,.5,.75,.999999999])coords.push([u,y/N+e]);
coords.push([1-Number.EPSILON,1],[0,Math.fround(2**-120)],[2**-52,Math.fround(2**-20)]);
let checks=0;const eq=(x,y,msg)=>{assert.deepEqual(x,y,msg);checks++};
function scan(missing,weight){
 const cf=coarse.map((v,i)=>missing&&i%3===0?null:v),ff=fine.map((v,i)=>missing&&i%4===0?null:v),n0=new Uint8Array(8),n1=new Uint8Array(8),f0=new Uint32Array(32),f1=new Uint32Array(32);
 let s0=0,s1=0;
 for(const [u,v]of coords){
  let x,y;
  if(weight>0){
   const f=a.fastRelief(ff,f0,u,v,true),xx=((u+1)-1)*12288,yy=clamp(v*6144,0,6143),g=b.pairFine(ff,f1,xx,yy,u,v);
   eq(f===null?NaN:f,g,'fine exact');
   if(f!==null&&weight>=1)x=f;else{const h=a.fastRelief(cf,n0,u,v,false);x=f===null?h:h+(f-h)*weight;}
   if(g===g&&weight>=1)y=g;else{const h=b.pairCoarse(cf,n1,xx*.5,Math.min(3071,yy*.5),u,v);y=g!==g?h:h+(g-h)*weight;}
  }else{x=a.fastRelief(cf,n0,u,v,false);y=b.pairCoarse(cf,n1,((u+1)-1)*6144,clamp(v*3072,0,3071),u,v);}
  eq(x,y,'blended exact');s0+=x;s1+=y;
 }
 eq(n0,n1,'coarse need mask');eq(f0,f1,'fine need counts');eq(s0,s1,'exact sum');
}
for(const missing of [false,true])for(const w of [0,.05,.43,1])scan(missing,w);
// Isolated ABBA hot interior CPU microbenchmark, not browser FPS.
const points=coords.slice(0,100000).map(([u,v])=>[.5+u*.02,.4+v*.02]);
function bench(mode){const n=new Uint8Array(8),f=new Uint32Array(32);let s=0;for(const [u,v]of points){let x;if(mode==='base'){const fineValue=a.fastRelief(fine,f,u,v,true),c=a.fastRelief(coarse,n,u,v,false);x=c+(fineValue-c)*.43;}else{const xx=((u+1)-1)*12288,yy=clamp(v*6144,0,6143),fineValue=b.pairFine(fine,f,xx,yy,u,v),c=b.pairCoarse(coarse,n,xx*.5,Math.min(3071,yy*.5),u,v);x=c+(fineValue-c)*.43;}s+=x;}return s;}
for(let i=0;i<7;i++){bench('base');bench('candidate');}
const timings=[];let oracle=null;for(const mode of ['base','candidate','candidate','base','base','candidate']){const start=performance.now(),x=bench(mode),ms=performance.now()-start;if(oracle===null)oracle=x;eq(x,oracle,'microbench exact');timings.push({mode,ms,checksum:x});}
console.log(JSON.stringify({status:'PASS',checks,coords:coords.length,scenarios:8,timings},null,2));
