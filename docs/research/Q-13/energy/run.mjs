import fs from 'node:fs';import path from 'node:path';import {pathToFileURL} from 'node:url';
import {prepareLW,prepareFrozenLW,spectralLW,planckBands,spectralBands,dustAbsRatio,iceAbsRatio,SIGMA} from './non-gray.mjs';
const obs=JSON.parse(fs.readFileSync(new URL('./tes-observations.json',import.meta.url))),opacity=JSON.parse(fs.readFileSync(new URL('./opacity.json',import.meta.url)));
const sum=a=>a.reduce((z,v)=>z+v,0),avg=a=>sum(a)/a.length,rmse=a=>Math.sqrt(avg(a.map(x=>x*x))),same=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const training=[[600,625],[650,675],[1050,1100]];
const ix=obs.bands.map(b=>spectralBands.findIndex(g=>same(b,g)));if(ix.some(i=>i<0))throw Error('spectral bins');
function grayGain(pc){const q=Math.min(100,Math.max(6,pc));return pc===0?1:1+.75*.004*(100*q)**.4551;}
function gray(Ts,Ta,pc,vis,{epsSurface=.98,angular=1.66}={}){
 const n=Ta.length,r=(grayGain(pc)-1)/n,gasT=(1-r)/(1+r),tr=(gasT**(angular/1.66))*Math.exp(-angular*vis/(2.6*n));
 const P=[Ts,...Ta].map(planckBands),bands=[],net=Array(n+1).fill(0);
 for(let b=0;b<spectralBands.length;b++){const dl=Array(n+1).fill(0),ul=Array(n+1).fill(0);
  for(let i=n-1;i>=0;i--)dl[i]=tr*dl[i+1]+(1-tr)*P[i+1][b];
  ul[0]=epsSurface*P[0][b]+(1-epsSurface)*dl[0];
  for(let i=0;i<n;i++)ul[i+1]=tr*ul[i]+(1-tr)*P[i+1][b];
  net[0]+=dl[0]-ul[0];for(let i=0;i<n;i++)net[i+1]+=ul[i]+dl[i+1]-ul[i+1]-dl[i];
  bands.push({lo:spectralBands[b][0],hi:spectralBands[b][1],olr:ul[n],downSurface:dl[0]});
 }const olr=sum(bands.map(b=>b.olr));return {olr,netLWsurface:net[0],netLWlayers:net.slice(1),bands,residual:sum(net)+olr};
}
const width=i=>obs.bands[i][1]-obs.bands[i][0];
const ti=obs.bands.map((b,i)=>training.some(t=>same(t,b))?i:-1).filter(i=>i>=0),hold=obs.bands.map((b,i)=>!training.some(t=>same(t,b))?i:-1).filter(i=>i>=0);
const co2hold=hold.filter(i=>obs.bands[i][0]>=550&&obs.bands[i][1]<=800);
function errors(pred,row,indices){return indices.map(i=>(pred[i]-row.bandRadiantEquivalentWm2[i])/width(i));}
function specBands(a){return ix.map(i=>a.bands[i].olr);}
function fit(row){
 const p=6.36,pc=6.0738,mu=Math.cos(row.emissionDeg*Math.PI/180),dustgrid=[0,.2,.5,.8,1.2,2.0],lower=Array.from({length:7},(_,i)=>Math.max(130,row.surfaceK-90+i*14)),upper=Array.from({length:10},(_,i)=>125+i*12);
 let best;
 // Fixed training channels only, equally weighted by their mean radiance density.
 for(const vis of dustgrid){
 const solver=prepareLW(pc,{pressureMbar:p,weights:[.5,.5],dust:{vis},mu});
 for(const Tl of lower)for(const Tu of upper){
  if(Tu>Tl+12)continue;
  const a=solver.evaluate(row.surfaceK,[Tl,Tu]),pred=specBands(a),err=rmse(errors(pred,row,ti));
  if(!best||err<best.trainRMSE){best={vis,Tl,Tu,trainRMSE:err,a,pred};}
 }}
 const {vis,Tl,Tu,trainRMSE,a,pred}=best,grayR=gray(row.surfaceK,[Tl,Tu],pc,vis,{angular:1/mu}),gp=specBands(grayR),
 fixed=spectralLW(row.surfaceK,[Math.max(130,row.surfaceK-30),Math.max(120,row.surfaceK-65)],pc,{pressureMbar:p,dust:{vis:.3},mu});
 const fixedGray=gray(row.surfaceK,[Math.max(130,row.surfaceK-30),Math.max(120,row.surfaceK-65)],pc,.3,{angular:1/mu});
 return {orbit:row.orbit,record:row.record,surfaceK:row.surfaceK,mu,vis,Tlower:Tl,Tupper:Tu,trainRMSE,
  holdErrorsNonGray:errors(pred,row,hold),holdErrorsGray:errors(gp,row,hold),gasHoldErrorsNonGray:errors(pred,row,co2hold),gasHoldErrorsGray:errors(gp,row,co2hold),fixedProfileHoldErrors:errors(specBands(fixed),row,hold),fixedGrayHoldErrors:errors(specBands(fixedGray),row,hold),
  observedBandEquivalent:row.bandRadiantEquivalentWm2,predictedNonGray:pred,predictedGray:gp,closure:a.residual};
}
function aggregate(records){
 const rows=records.selected.map(fit);
 function r(k){return rmse(rows.flatMap(x=>x[k]));}
 const nonGray=r('holdErrorsNonGray'),gray=r('holdErrorsGray'),gasNonGray=r('gasHoldErrorsNonGray'),gasGray=r('gasHoldErrorsGray');
 return {orbit:records.orbit,role:records.role,n:rows.length,trainRMSE:rmse(rows.map(x=>x.trainRMSE)),holdRMSE:nonGray,grayHoldRMSE:gray,gasHoldRMSE:gasNonGray,grayGasHoldRMSE:gasGray,fixedProfileHoldRMSE:r('fixedProfileHoldErrors'),fixedGrayHoldRMSE:r('fixedGrayHoldErrors'),improvement:1-nonGray/gray,
 spectralGate:nonGray<=.03&&nonGray<=.75*gray&&gasNonGray<=.75*gasGray,rows};
}
function diagnostic(){
 const rows=[];
 for(const T of [[210,200,170],[250,210,170],[285,245,190]])for(const [p,pc] of [[6.36,6.0738],[50,47],[100,91],[198,176]])for(const vis of [0,.5,1]){
 const options={pressureMbar:p,weights:[.5,.5],dust:{vis}},s=prepareLW(pc,options),a=s.evaluate(...[T[0],T.slice(1)]),g=gray(T[0],T.slice(1),pc,vis),
 f=prepareFrozenLW(pc,{...options,opacityTemperatures:T.slice(1)}).evaluate(T[0],T.slice(1));
 rows.push({T,p,pc,vis,spectralOLR:a.olr,grayOLR:g.olr,spectralNetSurface:a.netLWsurface,grayNetSurface:g.netLWsurface,spectralNetLayers:a.netLWlayers,grayNetLayers:g.netLWlayers,downSurface:a.downLW[0],grayDownSurface:sum(g.bands.map(x=>x.downSurface)),closure:a.residual,frozenOLRDiff:f.olr-a.olr,domain:a.domain});}
 const planckWeighted=[150,210,270,300].map(T=>{const b=planckBands(T),F=sum(b);const spectral=spectralBands.map(([lo,hi])=>hi===null?lo+100:(lo+hi)/2);
  return {T,dustAbsOverVis:sum(b.map((v,i)=>v*dustAbsRatio(spectral[i])))/F,h2oIceAbsOverVis:sum(b.map((v,i)=>v*iceAbsRatio(spectral[i])))/F,oldGrayDustAbsOverVis:1/2.6};});
 return {rows,planckWeighted};
}
export function main(){return {method:'No fit of gas opacity or pressure. Fixed training channels retrieve nuisance profile/aerosol only; separate orbit 34 and all holdout bands. Equivalent directional πI not hemispheric OLR.',training,holdout:hold.map(i=>obs.bands[i]),gate:'Independent held-out orbit: all holdout band RMSE<=0.03 W m^-2 (cm^-1)^-1 AND improves at least 25% relative to Q12 gray on same nuisance T/vis, CO2-region heldout improves >=25%. Separate numerical transmittance gate max absolute <=.08. Climate promotion additionally needs coupled holdout.',compressionHoldout:opacity.holdout.map(x=>({T:x.T,pMbar:x.pMbar,kMaxAbs:x.kMaxAbs,gridMaxAbs:x.gridMaxAbs,wing10MaxAbs:x.cutoff10MaxAbs})),sources:obs.records.map(x=>({orbit:x.orbit,role:x.role,sha:x.sha256})),spectrum:obs.records.map(aggregate),fixed:diagnostic()};}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url)console.log(JSON.stringify(main(),null,2));
