// Independent dry finite-volume comparison. No dependency on living-mars and no water.
import fs from 'node:fs';
import {pathToFileURL} from 'node:url';
export const SIGMA=5.670374419e-8,SOL=88775.244;
const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
const round=n=>Number.isFinite(n)?Number(n.toFixed(5)):null;
export function periodic(p,x) {
  if(!p.length)throw Error('missing independent forcing');
  x=(x%24+24)%24;
  let i=0;while(i<p.length && p[i][0]<=x)i++;
  const [a,y]=i?p[i-1]:[p.at(-1)[0]-24,p.at(-1)[1]];
  const [b,z]=i<p.length?p[i]:[24+p[0][0],p[0][1]];
  return y+(z-y)*(x-a)/(b-a);
}
export function filled(ch,key){
  const valid=(ch[key]??[]).filter(Boolean).map(d=>d.slice(0,2));
  if(!valid.length)return null;
  let maxGap=0;valid.forEach(([h],i)=>{let next=i===valid.length-1?valid[0][0]+24:valid[i+1][0];maxGap=Math.max(maxGap,next-h);});
  return {points:valid,occupied:valid.length,maxGapHours:maxGap};
}
export function boundary(ch, cfg={}) {
  const rad=filled(ch,'top7W'),lw=filled(ch,'skyReportedW'),strict=filled(ch,'skyStrictW'),a=filled(ch,'airK'),p=filled(ch,'pPa');
  if(!rad||!a||!p)throw Error('missing solar, air or pressure');
  const g=cfg.skyGray??.20, swGain=cfg.swGain??(1.237864/.94);
  return t=>{
    const airK=periodic(a.points,t),pressurePa=periodic(p.points,t);
    const sw=periodic(rad.points,t)*swGain;
    // Head-flagged DER is optional diagnostic only. Never read upwelling LW, skin or ground targets.
    const sky=cfg.reportedSky?lw:strict;
    const valid=sky&&sky.points.some(([h])=>Math.min(Math.abs(t-h),24-Math.abs(t-h))<1.6);
    const l=valid?periodic(sky.points,t):g*SIGMA*airK**4;
    return {airK,pressurePa,sw,lw:l,h:(cfg.sensible??1)*pressurePa/(188.92*airK)*730*.002*3};
  };
}
// solve z>=0 heat equation on a nonuniform column with no bottom flux. At z=0 radiation+air;
// interface exact for backward Euler/constant k; scalar Newton solves sigma*T_surface^4.
export function dryColumn(gamma,{n=26,initialK=212,dt=SOL/480,epsilon=1,albedo=.147}={}) {
  const cv=1.2e6,k=gamma*gamma/cv,delta=gamma/cv*Math.sqrt(SOL/Math.PI);
  const widths=Array.from({length:n},(_,i)=>.095*delta*1.1**i);
  const capacity=widths.map(d=>d*cv),face=widths.slice(1).map((w,i)=>2*k/(w+widths[i])),gs=2*k/widths[0];
  const inv=[],right=[],left=[],ct=capacity.map(c=>c/dt);
  for(let i=0;i<n;i++){
    left[i]=-(face[i-1]??0);const r=-(face[i]??0),a=ct[i]-left[i]-r;
    inv[i]=1/(a-(i?left[i]*right[i-1]:0));right[i]=r*inv[i];
  }
  const resp=new Float64Array(n),base=new Float64Array(n),T=new Float64Array(n).fill(initialK);
  function solve(out){
    for(let i=0;i<n;i++)out[i]=(out[i]-(i?left[i]*out[i-1]:0))*inv[i];
    for(let i=n-2;i>=0;i--)out[i]-=right[i]*out[i+1];
  }
  resp[0]=1;solve(resp);const Z=resp[0]+1/gs;
  let residual=0,cum=0,net=0,skin=initialK;
  return {T,widths,capacity,stats:()=>({maxStepResidual:residual,cumulativeResidual:cum,netEnergyJ:net}),
    step(f){
      for(let i=0;i<n;i++)base[i]=ct[i]*T[i];solve(base);
      const input=(1-albedo)*f.sw+epsilon*f.lw+f.h*f.airK;
      const flux=s=>input-epsilon*SIGMA*s**4-f.h*s;
      let s=skin;
      for(let j=0;j<7;j++){
        const d=(s-base[0]-Z*flux(s))/(1+Z*(4*epsilon*SIGMA*s**3+f.h));s-=d;
        if(Math.abs(d)<1e-10)break;
      }
      const q=flux(s);let diff=0;
      for(let i=0;i<n;i++){let x=base[i]+resp[i]*q;diff+=capacity[i]*(x-T[i]);T[i]=x;}
      const res=diff-dt*q;residual=Math.max(residual,Math.abs(res));cum+=res;net+=dt*q;skin=s;
      if(!Number.isFinite(s)||s<100||s>450)throw Error('unstable temperature'); return s;
    }
  };
}
export function curves(data,gamma,cfg={}) {
  const n=cfg.steps??480, spin=cfg.spin??70;
  const models=Object.fromEntries(Object.entries(data.sols).map(([s,c])=>[s,boundary(c,cfg)]));
  const forcing={};for(const [s,f] of Object.entries(models))forcing[s]=Array.from({length:n},(_,i)=>f((i+.5)*24/n)); 
  const seed=forcing[30],eq=(mean(seed.map(f=>.853*f.sw+f.lw))/SIGMA)**.25;
  const model=dryColumn(gamma,{n:cfg.layers??26,dt:SOL/n,initialK:eq,epsilon:cfg.epsilon??1,albedo:cfg.albedo??.147});
  let last=eq;for(let j=0;j<spin;j++)for(const f of seed)last=model.step(f); // sol30 forcing only; no target temperature.
  const ret={};
  for(let sol=30;sol<=35;sol++){
    const c=[[0,last]];
    for(let i=0;i<n;i++)c.push([(i+1)*24/n,last=model.step(forcing[sol][i])]);
    ret[sol]=c;
  }
  return {temps:ret,ledger:model.stats()};
}
function hourlyTemplate(data) {
  let bins=[];
  for(let i=0;i<48;i++){
    const vals=data.train.map(s=>data.sols[s].groundK[i]).filter(Boolean);
    if(vals.length)bins.push([mean(vals.map(d=>d[0])),mean(vals.map(d=>d[1]))]);
  }
  return bins;
}
export function score(data,solute,fn,series=false) {
  const pairs=data.sols[solute].groundK.filter(Boolean).map(x=>{
    const y=fn(x[0]);return {hour:x[0],obs:x[1],pred:y,error:y-x[1],n:x[2]};});
  const err=pairs.map(d=>d.error);
  const range=k=>{const pmin=pairs.reduce((a,b)=>a[k]<b[k]?a:b);const pmax=pairs.reduce((a,b)=>a[k]>b[k]?a:b);
    return {sampledMinK:round(pmin[k]),sampledMaxK:round(pmax[k]),rangeK:round(pmax[k]-pmin[k]),minAtLMST:round(pmin.hour),maxAtLMST:round(pmax.hour)};};
  const ob=range('obs'),pr=range('pred');
  const hourdiff=(a,b)=>((a-b+36)%24)-12;
  const obj={bins:pairs.length,hours:new Set(pairs.map(p=>Math.floor(p.hour))).size,
    RMSE_K:round(Math.sqrt(mean(err.map(x=>x*x)))),biasK:round(mean(err)),MAE_K:round(mean(err.map(Math.abs))),
    observed:ob,predicted:pr,sampledRangeErrorK:round(pr.rangeK-ob.rangeK),sampledPeakPhaseErrorH:round(hourdiff(pr.maxAtLMST,ob.maxAtLMST)),sampledTroughPhaseErrorH:round(hourdiff(pr.minAtLMST,ob.minAtLMST))};
  if(series)obj.pairs=pairs.map(p=>[round(p.hour),round(p.obs),round(p.pred),p.n]);
  return obj;
}
export function study(data) {
  const set=[30,31,34,35], opts=Array.from({length:11},(_,i)=>150+50*i);
  const fit=opts.map(g=>{const c=curves(data,g).temps;
    return {gamma:g,trainMeanRMSE:round(mean(data.train.map(s=>score(data,s,t=>periodic(c[s],t)).RMSE_K)))};});
  const chosen=fit.reduce((a,b)=>a.trainMeanRMSE<=b.trainMeanRMSE?a:b).gamma;
  const control=curves(data,chosen);
  const held=set.map(s=>[s,score(data,s,t=>periodic(control.temps[s],t),true)]);
  const tmpl=hourlyTemplate(data), constant=mean(tmpl.map(x=>x[1]));
  const baseline=set.map(s=>[s,{trainedHourPersistence:score(data,s,t=>periodic(tmpl,t)).RMSE_K,constantTrainMean:score(data,s,()=>constant).RMSE_K}]);
  const alt={};
  for(const [key,cfg] of Object.entries({skyGrayLow:{skyGray:.1},skyGrayHigh:{skyGray:.35},skyReportedObstruction:{reportedSky:true},solarLow:{swGain:1},solarHigh:{swGain:1.55},noWind:{sensible:0},twiceWind:{sensible:2},finerTime:{steps:960},twiceSpin:{spin:140}})){
    const c=curves(data,chosen,cfg);alt[key]=Object.fromEntries(data.holdout.map(s=>[s,score(data,s,t=>periodic(c.temps[s],t)).RMSE_K]));
  }
  const h=held.filter(([s])=>data.holdout.includes(s)).map(x=>x[1]);const biases=h.map(x=>x.biasK),rmse=mean(h.map(x=>x.RMSE_K));
  const gates={equalSolRMSE_K:round(rmse),rmsePass:rmse<=5,biasPass:biases.every(x=>Math.abs(x)<=3),sampledRangePass:h.every(x=>Math.abs(x.sampledRangeErrorK)<=10),coveragePass:h.every(x=>x.hours>=18&&x.pairs.some(a=>a[0]<6)&&x.pairs.some(a=>a[0]>=12&&a[0]<18))};
  return {selectedGamma:chosen,trainGrid:fit,metrics:Object.fromEntries(held),baselines:Object.fromEntries(baseline),gates,
    descriptivePass:Object.entries(gates).filter(([k])=>k.endsWith('Pass')).every(([,v])=>v),
    sensitivitiesHeldoutRMSE:alt,ledger:control.ledger,cleanIndependentValidation:false};
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
  const data=JSON.parse(fs.readFileSync(new URL('./bins.json',import.meta.url),'utf8'));
  const r=study(data);
  if(process.argv.includes('--write'))fs.writeFileSync(new URL('./results.json',import.meta.url),JSON.stringify(r,null,2)+'\n');
  console.log(JSON.stringify({gamma:r.selectedGamma,gates:r.gates,baselines:r.baselines,sensitivity:r.sensitivitiesHeldoutRMSE,ledger:r.ledger,cleanIndependentValidation:r.cleanIndependentValidation},null,2));
}

