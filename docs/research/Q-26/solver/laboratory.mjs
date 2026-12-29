import {advance,elapsed,coefficients,parameters} from './infiltration.mjs';
const rho=1000,mu=.001,g=9.81,area=Math.PI*(.026/2)**2;
function get(obs,soil,h){const r=obs.table1_rows.find(x=>x[0]===soil&&x[2]===h);if(!r)throw Error('missing table '+soil+h);
 return {K:r[9]*1e-4,theta:r[7],depth:r[11]*.01};}
function trial(obs,soil,head,psim,{useHeldK=false}={}){
 const x=get(obs,soil,10),y=get(obs,soil,head);
 // Controlled fixed head; a nonlimiting finite numerical donor, not native IX water.
 const p=parameters({areaM2:area,depthM:x.depth,deltaTheta:x.theta,viscosityPaS:mu,densityKgM3:rho,ambientPa:101325,vaporPa:3000,
   permeabilityM2:(useHeldK?y.K:x.K)*mu/(rho*g),gravityMS2:g,capillaryPa:rho*g*psim,headMode:'fixed',imposedHeadM:head*.01});
 return {p,state:{frontM:0,donorWaterKg:rho*p.areaM2*p.deltaTheta*p.depthM*1.1,donorSaltKg:0}};
}
function score(pred,pts){if(!pts.length)return null;
 let s=0,b=0,a=0,w=0;for(const [t,f] of pts){const p=pred(t),e=p-f;s+=e*e;b+=e;a+=Math.abs(e);w=Math.max(w,Math.abs(e));}
 return {n:pts.length,rmseCm:Math.sqrt(s/pts.length),maeCm:a/pts.length,biasCm:b/pts.length,maxAbsCm:w};}
function predict(obs,soil,h,psi,opt={}){
 const {p,state}=trial(obs,soil,h,psi,opt);
 const predict=t=>100*p.deltaTheta*advance(state,p,t).frontM;
 const c=coefficients(state,p),arrival=elapsed(0,p.depthM,c.alpha,c.beta,c.mobility);
 return {predict,arrival,theta:p.deltaTheta,K:p.permeabilityM2*rho*g/mu};
}
function fitTrain(obs,soil){
 const row=get(obs,soil,10),points=obs.fig3_series.find(x=>x.soil===soil&&x.head_cm===10).points.filter(([t,F])=>t>=0);
 const cost=h=>score(predict(obs,soil,10,h).predict,points).rmseCm**2;
 // Positive pressure only, fixed search range. All h10 points including finite capacity
 // discrepancies. No validation inputs affect calibration.
 let l=0,r=10,gr=(Math.sqrt(5)-1)/2;
 for(let i=0;i<80;i++){const a=r-gr*(r-l),b=l+gr*(r-l);if(cost(a)<cost(b))r=b;else l=a;}
 const psi=[0,10,(l+r)/2].reduce((a,b)=>cost(b)<cost(a)?b:a,0);
 return {soil,thetaTrain:row.theta,KTrainMS:row.K,trainPts:points.length,psiM:psi,pcPa:psi*rho*g,
  trainScore:score(predict(obs,soil,10,psi).predict,points),trainNoSuctionScore:score(predict(obs,soil,10,0).predict,points)};
}
export function laboratory(obs){
 const soils=[...new Set(obs.table1_rows.map(r=>r[0]))],fit=soils.map(s=>fitTrain(obs,s)),validation=[];
 for(const a of fit)for(const h of [20,40]){
   const all=obs.fig3_series.find(x=>x.soil===a.soil&&x.head_cm===h).points.filter(([t])=>t>=0);
   const fitStrict=predict(obs,a.soil,h,a.psiM),noStrict=predict(obs,a.soil,h,0),
         fitConditioned=predict(obs,a.soil,h,a.psiM,{useHeldK:true}),noConditioned=predict(obs,a.soil,h,0,{useHeldK:true});
   const cutoff=Math.min(fitStrict.arrival,noStrict.arrival,fitConditioned.arrival,noConditioned.arrival);
   const pre=all.filter(([t])=>t<=cutoff);
   const receiverFCm=get(obs,a.soil,10).theta*get(obs,a.soil,10).depth*100;
   validation.push({soil:a.soil,headCm:h,observations:all.length,observationsAboveTrainCapacity:all.filter(([t,F])=>F>receiverFCm).length,
    trainCapacityCm:receiverFCm,commonPreFrontPts:pre.length,commonCutoffSec:cutoff,
    conditionedMeasuredKMS:fitConditioned.K,thetaFromTrain:a.thetaTrain,modelBreakthroughSec:{
     strict:fitStrict.arrival,strictNoSuction:noStrict.arrival,conditioned:fitConditioned.arrival,conditionedNoSuction:noConditioned.arrival},
    all:{strict:score(fitStrict.predict,all),strictNoSuction:score(noStrict.predict,all),
      conditioned:score(fitConditioned.predict,all),conditionedNoSuction:score(noConditioned.predict,all)},
    commonPre:{strict:score(fitStrict.predict,pre),strictNoSuction:score(noStrict.predict,pre),
      conditioned:score(fitConditioned.predict,pre),conditionedNoSuction:score(noConditioned.predict,pre)}});
 }
 const aggregates={};for(const subset of ['all','commonPre']){
   aggregates[subset]={};
   for(const kind of ['strict','strictNoSuction','conditioned','conditionedNoSuction']){
     const v=validation.map(r=>r[subset][kind]).filter(x=>x&&x.n);
     aggregates[subset][kind]={curves:v.length,points:v.reduce((a,x)=>a+x.n,0),
      meanCurveRmseCm:v.reduce((a,x)=>a+x.rmseCm,0)/v.length,
      pooledRmseCm:Math.sqrt(v.reduce((a,x)=>a+x.n*x.rmseCm*x.rmseCm,0)/v.reduce((a,x)=>a+x.n,0))};
   }
 }
 return {source:'https://doi.org/10.1155/2018/8946948',sourcePDFSHA256:obs.source_pdf_sha256,
  semantics:'Fig3 plotted marker approximation, h10 only calibration, h20/40 untouched; all capped prediction score and common causal pre-breakthrough score; conditioning variant uses independently tabulated validation K but still training Δθ. Same-input no-capillary-suction baseline retains observed pond head and gravity.',
  fit,validation,aggregates};
}
export function satoControls(){
 return [[.2,8.57,63],[.4,10.60,20.5],[.6,12.82,7.9]].map(([beadDiameterMM,lambda,height1gMM],i)=>{
    const C=lambda**2/2,Kg=C/height1gMM/9.81,g=.38*9.81,zeroHeadTerminalMM=C/(Kg*g);
    return {beadDiameterMM,lambdaMMPerSqrtS:lambda,lambdaExtrapolated:i===2,observedTerrestrialTerminalHeightMM:height1gMM,
      C_mm2_s:C,Kg_mm_s_per_ms2:Kg,gravityMS2:g,zeroHeadTerminalMM,tubeLengthMM:136,
      maxWithinTubeMM:Math.min(136,zeroHeadTerminalMM),zeroHeadRiseRateAt20MM:C/20-Kg*g,capillaryOnlyRiseRateAt20MM:C/20,
      caveat:'fixed zero head control only; low-g actual reservoir head varies and trajectory not available; no quantitative flight fit'};
 });
}
