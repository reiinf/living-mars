// Independent read-only scan of IX chronology. No imports from Q25.
import {resolve,join} from 'node:path'; import {pathToFileURL} from 'node:url';
import {readFileSync} from 'node:fs'; import {createHash} from 'node:crypto';
const dir=resolve(process.argv[2]||'mars-q24-release'), output=process.argv[3]||'summary';
const base=JSON.parse(readFileSync(join(dir,'data/world.json')));
if(base.historyRevision!=='coupled-water-genesis-v1'||base.chapters[0].engine!=='climate-v9')throw Error('wrong physics');
const {createWorld}=await import(pathToFileURL(join(dir,'src/world.js'))), w=createWorld(base), sites={},DAY=86400000,tol=1e-10;
function row(age){let z=w.sample(w.epoch+age*DAY);return z.hydrology.sites.map((h,i)=>{const g=z.geochemistry.sites[i],W=h.liquid;return {age:idAge(age),id:g.siteId,waterKg:W,iceKg:h.ice,vaporKg:h.vapor,tC:h.groundTempC,salinity:g.saltMolKgWater,pco2Mbar:g.gasPartialsMbar.co2,flows:h.flows,flowBasisSeconds:h.numericalBoundary.elapsedSeconds,wet:W>0,warm:W>=1e-6&&h.groundTempC>=0&&h.groundTempC<=50&&(g.saltMolKgWater===0||g.saltMolKgWater>=.1)&&g.saltMolKgWater<=3};});}
const idAge=x=>Math.round(x*1e7)/1e7;
function scanRows(rows){ const s={wetIntervals:[],warmIntervals:[],maxLiquid:null,minTraceLiquid:null,wetReentries:0,lossOnlyFreeze:0,lossOnlyVapor:0,lossBoth:0,lossNetDespiteMelting:0,lossNetDespiteCondensation:0,waterClosureAbsMax:0,flowDeltaClosureAbsMax:0,fullSteps:0,warmToUnsupported:[],lastWet:null,firstWet:null,fullFreezeAtExit:null,rowsWithFreezeAndMelt:0,rowsWithEvapAndCondense:0};let prev=null,lastWet=false,lastWarm=false;
 for(const a of rows){let W=a.waterKg,old=prev;if(a.wet&&!lastWet){s.wetIntervals.push({start:a.age,end:a.age});s.wetReentries+=s.wetIntervals.length>1?1:0; s.firstWet??=a;}
 if(a.wet){s.wetIntervals.at(-1).end=a.age;s.lastWet=a; if(!s.maxLiquid||W>s.maxLiquid.waterKg)s.maxLiquid=a;if(W<1e-6&&(!s.minTraceLiquid||W<s.minTraceLiquid.waterKg))s.minTraceLiquid=a;}
 if(a.warm&&!lastWarm)s.warmIntervals.push({start:a.age,end:a.age});if(a.warm)s.warmIntervals.at(-1).end=a.age;
 if(old){let dW=W-old.waterKg,dI=a.iceKg-old.iceKg,dV=a.vaporKg-old.vaporKg;s.waterClosureAbsMax=Math.max(s.waterClosureAbsMax,Math.abs(dW+dI+dV));if(dW< -tol){ if(dI>tol&&dV>tol)s.lossBoth++;else if(dI>tol)s.lossOnlyFreeze++;else if(dV>tol)s.lossOnlyVapor++;if(dI< -tol)s.lossNetDespiteMelting++;if(dV< -tol)s.lossNetDespiteCondensation++; }
   if(old.warm&&!a.warm)s.warmToUnsupported.push({from:old,to:a});if(old.wet&&!a.wet)s.fullFreezeAtExit={from:old,to:a,deltaIceKg:dI,deltaVaporKg:dV};
   if(a.age-old.age===1&&Number.isInteger(old.age)){const f=old.flows;s.fullSteps++;const x=f.melt-f.freeze-f.evaporation+f.condensation, y=f.freeze-f.melt-f.sublimation+f.deposition,z=f.sublimation+f.evaporation-f.deposition-f.condensation;s.flowDeltaClosureAbsMax=Math.max(s.flowDeltaClosureAbsMax,Math.abs(dW-x),Math.abs(dI-y),Math.abs(dV-z));if(f.freeze>tol&&f.melt>tol)s.rowsWithFreezeAndMelt++;if(f.evaporation>tol&&f.condensation>tol)s.rowsWithEvapAndCondense++;}
 }lastWet=a.wet;lastWarm=a.warm;prev=a;
 }return s;}
const daily={};for(let age=0;age<=36525;age++){for(const a of row(age)){(daily[a.id]??=[]).push(a);}}
const summaries={},quarter={},events={};for(const [id,rows] of Object.entries(daily)){const s=summaries[id]=scanRows(rows),maxAge=Math.ceil((s.lastWet?.age||0)+1),minAge=Math.max(0,Math.floor((s.firstWet?.age||0)-1));const r=[];for(let age=minAge;age<=maxAge;age+=.25)r.push(row(age).find(a=>a.id===id));quarter[id]=scanRows(r);
 const near=new Set([0,1,36525,minAge,maxAge,...s.warmIntervals.flatMap(x=>[x.start,x.end,x.end+1]),...s.wetIntervals.flatMap(x=>[x.start,x.end,x.end+1])]);events[id]=rows.filter(a=>near.has(a.age));}
const result={source:'Published IX input; exact 0..36525 integer age plus quarter-day from nearest integer wet boundaries. flow residual uses previous integer sample; at integer endpoint current flow is for next day; do not use partial sample flow as previous elapsed flux.',base:{historyRevision:base.historyRevision,dataSHA256:createHash('sha256').update(readFileSync(join(dir,'data/world.json'))).digest('hex')},daily:summaries,quarter,events};
console.log(JSON.stringify(result,null,2));
