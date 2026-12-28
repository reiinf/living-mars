import fs from 'node:fs';import {makeGrid,mean,thermalStep,olr,orbit,dailySolar,dryReference,dryDiffusion,DAY,YEAR} from './thermal.mjs';
import {pathToFileURL} from 'node:url';
const obs=JSON.parse(fs.readFileSync(new URL('./modern-control.json',import.meta.url)));
const avg=a=>a.reduce((s,v)=>s+v,0)/a.length;
const rmse=(x,y)=>Math.sqrt(avg(x.map((v,i)=>(v-y[i])**2)));const b=makeGrid(36),n=b.length;
function interp(a,l){const i=b.findIndex(v=>v.lat>=l);if(i<=0)return i===0?a[0]:a.at(-1);const q=(l-b[i-1].lat)/(b[i].lat-b[i-1].lat);return a[i-1]*(1-q)+a[i]*q;}
const N=687,dt=YEAR/N*DAY;
const seasonal=Array.from({length:N},(_,d)=>{const orb=orbit((d+.5)*YEAR/N);return {...orb,insol:dailySolar(b,orb.ls,orb.swNormal)};});
export function run(p,pc,Dref=dryReference(),exponent=.4,{cycles=4,outside='flat',albedo=.25,gamma=250}={}){
 let T=b.map(()=>210),maxResidual=0,net=0,storage=0,annual=[],sums=Array.from({length:4},()=>[]),temps=Array.from({length:4},()=>[]),lsMinS=null,lsMaxS=null,warmNorth=null,warmSouth=null,prev=null,minK=1e9,maxK=0;
 for(let year=0;year<cycles;year++)for(let d=0;d<N;d++){
 const orb=seasonal[d],old=T,step=thermalStep(b,T,p,pc,orb,{Dspec:{Dref,exponent},dt,albedo,gamma,outside,insolation:orb.insol});T=step.T;maxResidual=Math.max(maxResidual,Math.abs(step.global.residual));
 if(year!==cycles-1)continue;
 const q=Math.floor(orb.ls/90),ir=step.olr;sums[q].push(ir);temps[q].push(T);annual.push({T,ir,ls:orb.ls});
 net+=step.global.absorbedJm2-step.global.emittedJm2;storage+=step.global.storedJm2;minK=Math.min(minK,...T);maxK=Math.max(maxK,...T);
 const N60=interp(T,60),S60=interp(T,-60);
 if(!warmNorth||N60>warmNorth.T)warmNorth={T:N60,ls:orb.ls};if(!warmSouth||S60>warmSouth.T)warmSouth={T:S60,ls:orb.ls};
 }
 const arrMean=a=>b.map((_,j)=>avg(a.map(v=>v[j]))),aT=arrMean(annual.map(v=>v.T)),aIR=arrMean(annual.map(v=>v.ir));
 const seasonalIR=sums.map(arrMean),seasonalT=temps.map(arrMean);
 const rows=obs.rows.map(row=>({lat:row[0],observed:row.slice(1,5),pred:seasonalIR.map(s=>interp(s,row[0])),annualPred:interp(aIR,row[0]),annualObserved:row[5]}));
 const phaseError=(a,c)=>Math.abs(((a-c+540)%360)-180);
 const training=rmse(rows.flatMap(r=>r.pred.slice(0,2)),rows.flatMap(r=>r.observed.slice(0,2))),holdout=rmse(rows.flatMap(r=>r.pred.slice(2)),rows.flatMap(r=>r.observed.slice(2)));
 const globalSeason=seasonalIR.map(a=>mean(b,a)),globalAnnual=mean(b,aIR),annualBias=globalAnnual-obs.globalAnnual,seasonChecks=globalSeason.map((s,i)=>Math.abs(s-obs.globalSeason[i])<=obs.globalSeasonSE[i]);
 return {p,pc,D:dryDiffusion(p,{Dref,exponent}),Dref,exponent,albedo,gamma,outside,cycles,maxResidual,annualEnergyMismatchJm2:net-storage,annualT:mean(b,aT),annualIR:globalAnnual,minK,maxK,equatorMinusPole:interp(aT,0)-.5*(interp(aT,-87.5)+interp(aT,87.5)),T60seasonal:[warmNorth,warmSouth],peakLagsDeg:[phaseError(warmNorth.ls,90),phaseError(warmSouth.ls,270)],globalSeason,seasonChecks,annualBias,trainingRMSE:training,holdoutRMSE:holdout,annualLatRMSE:rmse(rows.map(x=>x.annualPred),rows.map(x=>x.annualObserved)),KRC_RMSE:rmse(obs.krc.rows.map(r=>interp(aT,r[0])),obs.krc.rows.map(r=>r[1])),promotionGate:p===6.36?holdout<=10&&Math.abs(annualBias)<=2.4&&seasonChecks.every(Boolean):null,rows};
}
export function main(){const d=dryReference(),modern=[['noTransport',0,.4],['dryRhines',d,.4],['weak',.02,.4],['strong',.3,.4]].map(([label,Dref,x])=>({label,...run(6.36,6.0738,Dref,x)}));
 const pressures=[20,50,100,198].flatMap(p=>[[0,.4],[d,.4],[d,1]].map(([Dref,x])=>run(p,.889*p,Dref,x)));
 const boundary198=run(198,.889*198,d,.4,{outside:'tail'}),coldAlbedo=run(6.36,6.0738,d,.4,{albedo:.28}),warmAlbedo=run(6.36,6.0738,d,.4,{albedo:.22});
 return {scope:'only offline dry one-temperature energy budget; constant atmosphere mass in each run, no heat pulse, no latent terms or polar cover, no canonical new chapter',referenceD:d,predeclaredGate:'at modern pressure autumn/winter held-out 22 zonal OLR points RMSE<=10 W/m², annual within 2.4 and all global seasonal within measured 1σ; no retuning',modern,pressures,boundary198,coldAlbedo,warmAlbedo};}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url)console.log(JSON.stringify(main(),null,2));
