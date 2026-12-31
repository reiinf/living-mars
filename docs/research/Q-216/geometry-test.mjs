import {execFileSync} from 'node:child_process';
import assert from 'node:assert/strict';
import fs from 'node:fs';
const src=JSON.parse(execFileSync('python',['-B',new URL('./geometry.py',import.meta.url).pathname,'--dump'],{encoding:'utf8'}));
function compile(block){return new Function('w','h','r','b','mw','mh',`const clamp=(v,a,b)=>Math.max(a,Math.min(b,v)),T=Math.PI*2,n=w*h,idx=new Int32Array(n),rows=new Int32Array(n),us=new Float32Array(n),vs=new Float32Array(n),nx=new Float32Array(n),ny=new Float32Array(n),nz=new Float32Array(n),rim=new Float32Array(n),buffer={data:new Uint8ClampedArray(n*4)},ct=Math.cos(b),st=Math.sin(b);let count=0;${block}return {count,idx,rows,us,vs,nx,ny,nz,rim,alpha:buffer.data};`)};
const a=compile(src.old),b=compile(src.new);let seed=12345,checks=0,coords=0,worst=0;const rand=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/4294967296);
const cases=[];for(let i=0;i<60;i++){let w=20+Math.floor(rand()*420),h=20+Math.floor(rand()*420),r=Math.min(w*.447,h*.45)*(.78+rand()*12),tilt=(rand()-.5)*3.12;cases.push([w,h,r,tilt,1440,720]);}
for(const [w,h] of [[703,488],[600,416],[520,468],[628,716],[280,280],[281,279]])for(const zoom of [1,1.842,7.99,12.8])for(const tilt of [-1.56,0,.157,1.56])cases.push([w,h,Math.min(w*.447,h*.45)*zoom,tilt,1440,720]);
for(const x of cases){const u=a(...x),v=b(...x);assert.equal(u.count,v.count);checks++;coords+=u.count;for(const k of Object.keys(u).filter(k=>k!=='count')){assert.equal(Buffer.compare(Buffer.from(u[k].buffer),Buffer.from(v[k].buffer)),0,`${k}: ${x}`);checks++;}}
const timed=[];for(const x of [[600,416,600*.45*1.84,.5,1440,720],[520,468,520*.45*7.99,1.15,1440,720],[628,716,628*.45*7.99,.157,1440,720]]){let before=[],after=[];for(let i=0;i<12;i++){const order=i%2?[[b,after],[a,before]]:[[a,before],[b,after]];for(const [f,t] of order){const t0=performance.now();f(...x);t.push(performance.now()-t0)}}const med=x=>x.sort((u,v)=>u-v)[6];timed.push({x,beforeMs:med(before),afterMs:med(after)})}
const result={status:'PASS',checks,cases:cases.length,coords,timed};console.log(JSON.stringify(result));if(process.argv[2])fs.writeFileSync(process.argv[2],JSON.stringify(result,null,2)+'\n');
