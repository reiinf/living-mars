// Deterministic stress box, NOT a natural parameter distribution or statistical confidence.
import assert from 'node:assert/strict';import {pathToFileURL} from 'node:url';
import {P0} from './energy.mjs';
function response(p,A,fit){
 const q=Math.max(6,Math.min(100,p)),eq=x=>(586.2*(1-A)/4*(1+.75*.004*(100*x)**.4551)/5.670374419e-8)**.25;
 return fit*(eq(q)-eq(P0))+.017*(p-q);
}
export function stress(){
 let seed=19731117;const R=()=>((seed=(1664525*seed+1013904223)>>>0)/4294967296);
 const points=Array.from({length:4096},()=>[.22+.06*R(),.97+.06*R()]);
 return [10,50,100,175].map(p=>{const corners=[.22,.28].flatMap(a=>[.97,1.03].map(k=>response(p,a,k))),probe=points.map(([a,k])=>response(p,a,k));
 const min=Math.min(...corners),max=Math.max(...corners);assert.ok(probe.every(v=>v>=min&&v<=max));return {pCO2Mbar:p,withinDryFit:p>=6&&p<=100,cornersK:[min,max],seeded4096K:[Math.min(...probe),Math.max(...probe)],scope:'declared parameter box, not climate CI'};});
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url)console.log(JSON.stringify(stress(),null,2));
