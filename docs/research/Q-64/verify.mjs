import assert from 'node:assert/strict';import {writeFile} from 'node:fs/promises';import {Solver,unpack,compare} from './model.mjs';
let tests=0;function ck(x){assert.ok(x);tests++;}function reject(f){assert.throws(f);tests++;}
let seed=64;function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32;}function u(a,b){return a+(b-a)*rand();}
const uniform=(n,val)=>new Float64Array(n).fill(val),g=3.71,nu=1.5e-6,n=.0545;
function input(z,A,v,rows=1,cols=z.length,d=1,w=1){return {rows,cols,dy:w,z:Float64Array.from(z),area:Float64Array.from(A),dx:uniform(rows,d),initial:Float64Array.from(v),mask:new Uint8Array(rows*cols).fill(1)};}
function solve(x,dt=1,duration=dt,opts={}){return new Solver(x,opts).run({dt,duration,record:1});}
let maxErr=0,maxMass=0,maxPE=0,maxMirror=0;
for(let k=0;k<400;k++){
 const z=[u(0,8),u(0,8)],A=[10**u(-1,2),10**u(-1,2)],v=[u(0,10)*A[0],u(0,10)*A[1]],d=u(.25,30),w=u(.25,30),dt=10**u(-3,4);
 let src=z[0]+v[0]/A[0]>=z[1]+v[1]/A[1]?0:1,dst=1-src;
 const D=z[src]-z[dst]+v[src]/A[src]-v[dst]/A[dst],h=v[src]/A[src]-Math.max(0,z[dst]-z[src]),inv=1/A[src]+1/A[dst];
 function flux(x){
  const hh=h-x/A[src],dd=D-x*inv;if(!(hh>0&&dd>0))return 0;
  // Independently use original drag equation g h S = B u + C u².
  const a=3*nu/hh,b=g*n*n/hh**(1/3),c=g*hh*dd/d;
  return w*hh*2*c/(a+Math.sqrt(a*a+4*b*c));
 }
 let expected=0;
 if(h>0&&D>0){let lo=0,hi=Math.min(v[src],D/inv,h*A[src],dt*flux(0));for(let j=0;j<110;j++){const m=(lo+hi)/2;if(m<dt*flux(m))lo=m;else hi=m;}expected=(lo+hi)/2;}
 const r=solve(input(z,A,v,1,2,d,w),dt),a=r.final,actual=v[src]-a[src];maxErr=Math.max(maxErr,Math.abs(actual-expected)/Math.max(1,expected));ck(Math.abs(actual-expected)<3e-10*Math.max(1,expected));
 const mr=Math.abs(v[0]+v[1]-a[0]-a[1]);maxMass=Math.max(maxMass,mr);ck(mr<1e-12*Math.max(1,v[0]+v[1]));ck(a[0]>=0&&a[1]>=0);
 const pe=(x)=>z[0]*x[0]+z[1]*x[1]+x[0]**2/(2*A[0])+x[1]**2/(2*A[1]),delta=pe(a)-pe(v);ck(delta<1e-11*Math.max(1,pe(v)));
 maxPE=Math.max(maxPE,Math.abs(r.rows.at(-1).PE_residual_J));
 const rr=solve(input([...z].reverse(),[...A].reverse(),[...v].reverse(),1,2,d,w),dt),m=Math.max(Math.abs(rr.final[1]-a[0]),Math.abs(rr.final[0]-a[1]));maxMirror=Math.max(maxMirror,m);ck(m<1e-11*Math.max(1,v[0]+v[1]));
}
const synthetics={};
for(const [name,z,v] of [['dry',[0,1,0],[0,0,0]],['closed_sill',[0,1,0],[.5,0,0]],['exact_sill',[0,1,0],[1,0,0]],['perched',[0,10,5,4],[1,0,0,2]],['two_sills',[0,1,0,2,0],[10,0,0,0,0]],['flat_rest',[0,0,0],[1,1,1]]]){
 const x=input(z,z.map(()=>1),v),r=solve(x,.1,60),f=r.final;
 if(['dry','closed_sill','exact_sill','flat_rest'].includes(name))ck(v.every((x,i)=>x===f[i]));
 if(name==='perched')ck(f[0]===1&&f[1]===0);
 if(name==='two_sills')ck(f[4]>0);
 ck(Math.abs(r.rows.at(-1).volume_residual_m3)<1e-11);
 ck(Math.abs(r.rows.at(-1).PE_residual_J)<1e-7);
 ck(v.every((x,i)=>solve(input(z,z.map(()=>1),v),1,60,{mobile:false}).final[i]===x));
 synthetics[name]=Array.from(f);
}
const x=input([0,0,0,0],[1,1,1,1],[1,0,0,0],2,2);
ck(solve({...x,valid:Uint8Array.from([1,0,0,1])},1,100).final.every((a,i)=>a===x.initial[i]));
// Strong typed/finite/resource/shape guards; no raw unsafe native pointers.
for(const bad of [
 {...x,rows:0},{...x,cols:1e9},{...x,rows:1.5},{...x,dy:NaN},{...x,dy:0},{...x,dy:1e20},
 {...x,z:new Float32Array(4)},{...x,z:new Float64Array(3)},{...x,z:Float64Array.from([0,0,NaN,0])},
 {...x,area:Float64Array.from([1,1,0,1])},{...x,area:Float64Array.from([1,1,1e-30,1])},{...x,dx:Float64Array.from([1,Infinity])},
 {...x,initial:Float64Array.from([1,-.01,0,0])},{...x,initial:Float64Array.from([1,Infinity,0,0])},
 {...x,mask:Uint8Array.from([1,0,2,1])},{...x,mask:new Uint8Array(3)},
 {...x,valid:Uint8Array.from([0,1,1,1])},{...x,valid:new Uint8Array(4)},
 {...x,z:new Float64Array(new SharedArrayBuffer(32))}
])reject(()=>new Solver(bad));
for(const bad of [{n:NaN},{nu:0},{g:Infinity},{mobile:'true'}])reject(()=>new Solver(x,bad));
const s=new Solver(x);
for(const bad of [{duration:-1},{duration:Infinity},{dt:0},{dt:NaN},{dt:1e-12},{record:0},{record:1.1},{record:10000},{onProgress:3}])reject(()=>s.run(bad));
for(const bad of [new ArrayBuffer(23),new ArrayBuffer(24),new Uint8Array(24),new SharedArrayBuffer(24)])reject(()=>unpack(bad));
const fake=new ArrayBuffer(24);new Uint8Array(fake).set([...('LMQ64V1\0')].map(c=>c.charCodeAt(0)));let dv=new DataView(fake);dv.setUint32(8,999999999,true);dv.setUint32(12,2,true);reject(()=>unpack(fake));dv.setUint32(8,2,true);reject(()=>unpack(fake));
const snapshot=new Solver(x);x.initial.fill(123);ck(snapshot.run({duration:0}).final[0]===1); // caller mutation cannot alter retained state
const testInput=input([0,0],[1,1],[1,0]);
const progressSafe=new Solver(testInput).run({duration:2,dt:1,record:2,onProgress:r=>{r.volume_residual_m3=999;r.outside_m3=-999;r.PE_residual_J=NaN;}});
ck(progressSafe.rows.every(r=>Math.abs(r.volume_residual_m3)<1e-10&&r.outside_m3===0&&Number.isFinite(r.PE_residual_J)));
for(const [v,m] of [[Float64Array.from([1,NaN]),new Uint8Array([1,1])],[Float64Array.from([1,-1]),new Uint8Array([1,1])],[Float64Array.from([1,0]),new Uint8Array([2,1])]])reject(()=>compare(progressSafe,progressSafe.final,v,m));
reject(()=>compare(progressSafe,Float64Array.from([1e308,1e308]),Float64Array.from([0,0]),Uint8Array.from([0,0])));
const repeat=new Solver(testInput);const first=repeat.run({duration:0});first.pruning.remaining_faces=-999;ck(repeat.run({duration:0}).pruning.remaining_faces>=0);
const out={assertions:tests,random_pairs:400,max_normalized_transfer_error:maxErr,max_pair_mass_residual_m3:maxMass,max_pair_PE_residual_J:maxPE,max_mirror_m3:maxMirror,synthetics};
await writeFile(process.argv[2],JSON.stringify(out,null,2)+'\n');console.log(out);
