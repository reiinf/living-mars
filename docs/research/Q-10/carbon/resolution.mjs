// Same horizon, independent spatial and temporal refinement; post-heat Earth days 6184..6870.
// No fitting from mesh results; .5 and .25 day climate substeps use one daily geological ledger.
import {reference,replay} from './replay.mjs';const h=6870,ref=reference(h),out=[];
for(const [label,c] of Object.entries({reference:{},weak:{D0:.0075,tauHi:.265},warm:{D0:.03,tauHi:.8}}))for(const [n,dt] of [[36,1],[36,.5],[72,1],[72,.5],[90,.25]]){
 const z=replay(ref,{h,...c,n,dt});out.push({label,n,dt,p:z.finalYear.P,swing:z.finalYear.pressureSwing,capN:z.finalYear.capN[1],capS:z.finalYear.capS[1],gross:z.finalYear.grossCondensedMbarInLastMY,grossReturn:z.finalYear.grossSublimatedMbarInLastMY,firstDay:z.ageFirst,maxLocalUniformBudgetError:z.maxEnergyJm2});}
console.log(JSON.stringify(out,null,2));
