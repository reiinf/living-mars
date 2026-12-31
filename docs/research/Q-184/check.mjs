import {resultVector} from './selector.mjs';
function req(v,msg){if(!v)throw Error(msg)}
export function compare(s,ref,rows,cols){
 const x=resultVector(s),n=rows*2,p=n+cols,q=p+cols;req(x.length===ref.length,'reference length');let maxCostAbs=0,maxCostRel=0,maxBudget=0,maxAgg=0,maxAggRel=0,checks=0;
 for(let i=0;i<n;i+=2){req(x[i]===ref[i],'decision code mismatch row '+i/2+' '+x[i]+' '+ref[i]);const e=Math.abs(x[i+1]-ref[i+1]);maxCostAbs=Math.max(maxCostAbs,e);maxCostRel=Math.max(maxCostRel,e/Math.max(1e-300,Math.abs(ref[i+1])));req(e<=3e-13*Math.abs(ref[i+1])+1e-24,'charge mismatch');checks+=2}
 for(let i=n;i<p;i++){const e=Math.abs(x[i]-ref[i]);maxBudget=Math.max(maxBudget,e);req(e<=1e-17,'budget mismatch');checks++}
 for(let i=p;i<q;i++){req(x[i]===ref[i],'unresolved count mismatch');checks++}
 for(let i=q;i<x.length;i++){const e=Math.abs(x[i]-ref[i]);maxAgg=Math.max(maxAgg,e);maxAggRel=Math.max(maxAggRel,e/Math.max(1e-300,Math.abs(ref[i])));req(e<=2e-14*Math.abs(ref[i])+2e-15,'aggregation mismatch');checks++}
 req(s.complete===(s.missing===0),'partial/complete flag');return {checks,maxCostAbs,maxCostRel,maxBudget,maxAgg,maxAggRel,missing:s.missing}
}
