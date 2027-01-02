/** Independent synthetic codec test. Deliberately stresses ordinary floating-point values,
 * ref/int deltas, varied arity, null/bool/UTF-8; canonical DAG exact tests live in Q281.
 */
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {encodeFragment,decodeFragment} from '../Q-281/graph-codec.mjs';
let n=0;const ck=(b,msg)=>{if(!b)throw Error(msg);n++};
const shape=[['a','b','c','d'],['x'],[],['x','y']];
let seed=175;const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)|0;return seed>>>0};
const vals=[null,false,true,-0,0,Number.MIN_VALUE,-Number.MIN_VALUE,1,-1,Math.PI,-Math.PI,1e100,-1e-100,Number.MAX_SAFE_INTEGER,-Number.MAX_SAFE_INTEGER,2**49-1,-(2**49)+1,2**49,-(2**49),'','Капля\nводы ☃','é'];
const nodes=[];
for(let i=0;i<20000;i++){
 const sid=(rng()%5)-1,len=sid<0?rng()%16:shape[sid].length;
 const v=[];for(let j=0;j<len;j++){
  const t=rng()%5;if(t===0&&i)v.push([rng()%i]);else if(t===1)v.push((rng()-2**31)*0.00003123456789);else if(t===2)v.push((rng()-2**31)*100000);else v.push(vals[rng()%vals.length]);
 } nodes.push([sid,...v]);
}
const x={schema:'living-mars-prefix-fragment-v1',slot:-1,nodeStart:0,frameStart:0,nodes,frames:[[111,222,nodes.length-1,0,1]],meta:{date:'example',series:[0,1,2]},shapes:shape},pin={nodeCount:nodes.length,frameCount:1};
const b=encodeFragment(x,shape),r=decodeFragment(b,null,pin);
ck(r.nodes.length===x.nodes.length,'node count');
for(let i=0;i<nodes.length;i++){ck(r.nodes[i].length===nodes[i].length,'arity');for(let j=0;j<nodes[i].length;j++){const v=nodes[i][j],a=r.nodes[i][j];ck(Array.isArray(v)?Array.isArray(a)&&a.length===1&&v[0]===a[0]:Object.is(v,a),'atom exact '+i+' '+j)}}
ck(JSON.stringify(r.meta)===JSON.stringify(x.meta)&&JSON.stringify(r.frames)===JSON.stringify(x.frames),'metadata');
let rejects=0;
for(const cut of [0,1,7,8,9,10,Math.floor(b.length/2),b.length-1]){
 try{decodeFragment(b.slice(0,cut),null,pin);throw Error('accepted truncated '+cut)}catch(e){if(String(e).includes('accepted truncated'))throw e;rejects++}
}
for(const p of [{nodeCount:nodes.length+1,frameCount:1},{nodeCount:nodes.length,frameCount:0}]){
 try{decodeFragment(b,null,p);throw Error('accepted invalid pin')}catch(e){if(String(e).includes('accepted invalid pin'))throw e;rejects++}
}
const extra=new Uint8Array(b.length+1);extra.set(b);
try{decodeFragment(extra,null,pin);throw Error('accepted trailing byte')}catch(e){if(String(e).includes('accepted trailing byte'))throw e;rejects++}
const result={status:'PASS',checks:n,independentNodes:nodes.length,bytes:b.length,corruptRejected:rejects,sourceSHA:createHash('sha256').update(fs.readFileSync(new URL('../Q-281/graph-codec.mjs',import.meta.url))).digest('hex')};fs.writeFileSync(new URL('./codec-results.json',import.meta.url),JSON.stringify(result,null,2)+'\n');console.log(result);
