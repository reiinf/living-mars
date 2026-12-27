import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
const here=path.dirname(fileURLToPath(import.meta.url));
const q7=[process.env.MARS_Q7,path.resolve(here,'../../Q-07/meda'),path.resolve(here,'../living-mars/docs/research/Q-07/meda')].find(x=>x&&fs.existsSync(path.join(x,'run.mjs')));
if(!q7) throw Error('Provide MARS_Q7 pointing at Q-07/meda');
const {dryColumn,SIGMA,SOL,score,periodic}=await import(pathToFileURL(path.join(q7,'run.mjs')).href);
const json=f=>JSON.parse(fs.readFileSync(f,'utf8')); const avg=a=>a.reduce((s,x)=>s+x,0)/a.length;const R=x=>Number(x.toFixed(5));
const GRID=Array.from({length:11},(_,n)=>150+50*n);
export function linear(pts,x){if(!pts.length)throw Error('missing independent forcing series');let hi=pts.length,lo=0;while(lo<hi){const j=(lo+hi)>>1;if(pts[j][0]<=x)lo=j+1;else hi=j;}if(lo===0)return pts[0][1];if(lo===pts.length)return pts.at(-1)[1];const [a,y]=pts[lo-1],[b,z]=pts[lo];return y+(z-y)*(x-a)/(b-a);}
// Assemble forcing as its own type. This object cannot contain skin T, upwelling LW, flux residuals, or future target data.
export function forcingOnly(data,env,mode='figureMid',steps=480){
 const first=+Object.keys(data.sols)[0],last=+Object.keys(data.sols).at(-1);const channels={};const cov={};
 for(const c of ['airK','pPa','top7W',...(mode==='gray'?[]:[mode==='reported'?'skyReportedW':'radW'])]){
  const pts=[],by={};for(let s=first;s<=last;s++){
   const src=c==='radW'?env.sols[s]?.radW:data.sols[s]?.[c];const cells=(src??[]).filter(Boolean);if(!cells.length)throw Error(`missing ${c} for sol ${s}`);
   const idx=c==='radW'?({figureLow:2,figureHigh:3,figureLowInstrument:2,figureHighInstrument:3}[mode]??1):1;
   const sig=mode==='figureLowInstrument'?-6.9:mode==='figureHighInstrument'?6.9:0;
   const points=cells.map(d=>[24*s+d[0],Math.max(0,d[idx]+(c==='radW'?sig:0))]);by[s]=points;pts.push(...points);
  }
  // Bracket dot-clock edges with adjacent actual published panels; PDS extractor contains only experiment dates, so use first/last-sol periodic edges for <24h endpoints, counted below.
  for(const [s,k] of [[first-1,first],[last+1,last]]){let points;
   if(c==='radW'&&env.sols[s]){const idx=({figureLow:2,figureHigh:3,figureLowInstrument:2,figureHighInstrument:3}[mode]??1),sig=mode==='figureLowInstrument'?-6.9:mode==='figureHighInstrument'?6.9:0;points=env.sols[s].radW.filter(Boolean).map(d=>[s*24+d[0],d[idx]+sig]);}
   else points=by[k].map(p=>[p[0]+24*(s-k),p[1]]);
   pts.push(...points);
  }
  pts.sort((a,b)=>a[0]-b[0]);channels[c]=pts;cov[c]={};
  for(let s=first;s<=last;s++){const gaps=[];for(let i=1;i<pts.length;i++)if(pts[i][0]>=24*s&&pts[i-1][0]<24*(s+1))gaps.push(pts[i][0]-pts[i-1][0]);cov[c][s]={bins:by[s].length,maxGapH:R(Math.max(...gaps)),spansLongGap:gaps.some(g=>g>3)};}
 }
 const seq={}, samples={}; for(let s=first;s<=last;s++){
  seq[s]=Array.from({length:steps},(_,i)=>{const t=s*24+(i+.5)*24/steps;const airK=linear(channels.airK,t),pressurePa=linear(channels.pPa,t);return {airK,pressurePa,sw:linear(channels.top7W,t)*(1.237864/.94),lw:mode==='gray'?.20*SIGMA*airK**4:linear(channels[mode==='reported'?'skyReportedW':'radW'],t),h:pressurePa/(188.92*airK)*730*.002*3};});
  const lw=seq[s].map(d=>d.lw);samples[s]={minW:R(Math.min(...lw)),meanW:R(avg(lw)),maxW:R(Math.max(...lw))};
 }
 return {seq,samples,cov,first,last,steps};
}
export function predict(forcing,gamma){const {first,last,steps,seq}=forcing;const eq=(avg(seq[first].map(f=>.853*f.sw+f.lw))/SIGMA)**.25;const col=dryColumn(gamma,{n:26,initialK:eq,dt:SOL/steps,epsilon:1,albedo:.147});let skin=eq;for(let spin=0;spin<70;spin++)for(const f of seq[first])skin=col.step(f);
 const temps={};for(let s=first;s<=last;s++){let rows=[[0,skin]];seq[s].forEach((f,i)=>rows.push([(i+1)*24/steps,skin=col.step(f)]));temps[s]=rows;}
 return {temps,ledger:col.stats()};}
function evalS(data,model,sols){return Object.fromEntries(sols.map(s=>[s,score(data,s,t=>linear(model.temps[s],t))]));}
function choose(data,forcing){const grid=GRID.map(g=>{const sc=Object.values(evalS(data,predict(forcing,g),data.train));return [g,R(avg(sc.map(v=>v.RMSE_K)))];});return {grid,gamma:grid.reduce((a,b)=>a[1]<=b[1]?a:b)[0]};}
function stats(held){const h=Object.values(held);return {meanRMSE_K:R(avg(h.map(x=>x.RMSE_K))),RMSEPass:avg(h.map(x=>x.RMSE_K))<=5,biasPass:h.every(x=>Math.abs(x.biasK)<=3),rangePass:h.every(x=>Math.abs(x.sampledRangeErrorK)<=10),coveragePass:h.every(x=>x.hours>=18)};}
export function study(data,env){const {holdout,train}=data, series={};for(const mode of ['gray','figureMid','reported','figureLow','figureHigh','figureLowInstrument','figureHighInstrument'])series[mode]=forcingOnly(data,env,mode);
 const out={},fitted={};for(const mode of ['gray','figureMid','reported']){const f=series[mode],trainFit=choose(data,f),m=predict(f,trainFit.gamma),held=evalS(data,m,holdout);fitted[mode]=trainFit.gamma;out[mode]={trainFit,held,gates:stats(held),ledger:m.ledger,skyRange:f.samples};}
 const common={};for(const mode of Object.keys(series)){const m=predict(series[mode],fitted.figureMid),held=evalS(data,m,holdout);common[mode]={gamma:fitted.figureMid,held,gates:stats(held),ledger:m.ledger};}
 const tpl=[];for(let i=0;i<48;i++){const rows=train.map(s=>data.sols[s].groundK[i]).filter(Boolean);if(rows.length)tpl.push([avg(rows.map(d=>d[0])),avg(rows.map(d=>d[1]))]);}
 const persist=Object.fromEntries(holdout.map(s=>[s,score(data,s,t=>periodic(tpl,t))]));const coverageNightAndAfternoon=Object.fromEntries(holdout.map(s=>{const h=data.sols[s].groundK.filter(Boolean).map(d=>d[0]);return [s,h.some(x=>x<6)&&h.some(x=>x>=12&&x<18)];}));for(const row of [...Object.values(out),...Object.values(common)])row.gates.coveragePass&&=Object.values(coverageNightAndAfternoon).every(Boolean);
 return {train,holdout,primaryCase:'figureMid (published-figure reconstruction, not original numeric archive)',fits:out,fixedGammaComparison:common,localTimeTrainingPersistence:persist,persistenceMeanRMSE_K:R(avg(Object.values(persist).map(v=>v.RMSE_K))),forcingCoverage:series.figureMid.cov,coverageNightAndAfternoon,reportingOnly:true,clearedForLive:false};}
export function loadSets(){return {historical:json(path.join(q7,'bins.json')),prospective:json(path.join(here,'bins.json')),env:json(path.join(here,'published-envelope.json'))};}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){const {historical,prospective,env}=loadSets(),out={schema:1,historical:study(historical,env),prospective:study(prospective,env)};if(process.argv.includes('--write'))fs.writeFileSync(path.join(here,'results.json'),JSON.stringify(out,null,2)+'\n');for(const [k,v] of Object.entries(out).slice(1))console.log(k,JSON.stringify(Object.fromEntries(Object.entries(v.fits).map(([m,row])=>[m,{gamma:row.trainFit.gamma,...row.gates}]))),v.persistenceMeanRMSE_K);}
