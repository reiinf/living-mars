import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url)),find=xs=>xs.filter(Boolean).find(fs.existsSync),sha=b=>createHash('sha256').update(b).digest('hex');
const project=[process.env.MARS_Q16_ROOT,path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q15')].filter(Boolean).find(p=>fs.existsSync(path.join(p,'docs/research/Q-10/carbon/vl_avep.dat')));
if(!project)throw Error('Missing published Q15 project');
export const constants={radiusM:3389500,radiusGravityM:3396000,marsMassKg:6.4171e23,G:3.71,latentJkg:590000,modelDaySeconds:86400,yearEarthDays:687,epochLs:274.1,epochLsSource:'NASA RP1349 Mars ephemeris 2000 Jan 1 0 DT (approx +~64 s vs UTC), https://eclipse.gsfc.nasa.gov/TYPE/mars1.html'};
const {radiusM:R,radiusGravityM:RG,marsMassKg:MM,G,latentJkg:L,modelDaySeconds:DT,epochLs:ELS}=constants,AREA=4*Math.PI*R*R,KG=AREA*100/G,RAD=Math.PI/180;
const obs=JSON.parse(fs.readFileSync(path.join(here,'observations.json'))),sum=x=>x.reduce((s,v)=>s+v,0),mean=x=>sum(x)/x.length,wrap=x=>((x%360)+360)%360,ad=(a,b)=>Math.abs(wrap(a-b+180)-180);
const PInt=(l,u)=>l===2?(u**3-u)/2:l===3?(5*u**4/8-3*u*u/4):NaN;
export const bands=Array.from({length:36},(_,i)=>{const lo=-90+i*5,hi=lo+5,u=Math.sin(lo*RAD),v=Math.sin(hi*RAD);return {lo,hi,u,v,w:(v-u)/2,area:AREA*(v-u)/2};});
const expected={Q13:'e510fb0ce803fb3ab4eebd3ff3b2bf8088f8539153a92fb51815d4fcb318e63b',Q15:'3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0'};
export function loadCSV(f,expectedSHA){
 if(!f)throw Error('missing model CSV; regenerate published model driver');
 const bytes=fs.readFileSync(f),digest=sha(bytes);if(expectedSHA&&digest!==expectedSHA)throw Error('model SHA mismatch');
 const rows=bytes.toString().trim().split(/\r?\n/),h=rows.shift().split(',');
 const headers=['model_day','midstep_Ls_deg','PdryMbar',...bands.flatMap(b=>['groundK','lowerK','upperK','CO2iceKgM2'].map(k=>k+'_'+b.lo+'_'+b.hi))];if(h.join(',')!==headers.join(','))throw Error('band order mismatch');
 const r=rows.map((line,i)=>{const z=line.split(',').map(Number);if(z.length!==147||z.some(v=>!Number.isFinite(v))||z[0]!==i+1||z[1]<0||z[1]>=360||z[2]<=0)throw Error('bad daily row');const ice=bands.map((b,j)=>z[6+4*j]);if(ice.some(x=>x<0))throw Error('negative frost');return {i,day:z[0],ls:z[1],p:z[2],ground:bands.map((b,j)=>z[3+4*j]),ice};});
 if(r.length!==constants.yearEarthDays)throw Error('expect one full model year');
 return {digest,rows:r};
}
function weights(lo,hi){return bands.map(b=>AREA/2*Math.max(0,Math.sin(Math.min(b.hi,hi)*RAD)-Math.sin(Math.max(b.lo,lo)*RAD)));}
const maxOf=(r,fn)=>r.reduce((a,b)=>fn(a)>=fn(b)?a:b),minOf=(r,fn)=>r.reduce((a,b)=>fn(a)<=fn(b)?a:b);
function stats(r,fn){const max=maxOf(r,fn),min=minOf(r,fn);return {max:fn(max),maxLs:max.ls,maxDay:max.day,min:fn(min),minLs:min.ls,minDay:min.day,amplitude:fn(max)-fn(min),mean:mean(r.map(fn))};}
function degWindow(rows,a,b){return rows.filter(r=>wrap(r.ls-a)<wrap(b-a));}
function areaTime(rows,ws,min,peak){const d=wrap(peak.ls-min.ls);let count=0,time=0,positiveMass=0,negativeMass=0;for(let i=1;i<rows.length;i++){const a=rows[i-1],b=rows[i];if(wrap(b.ls-min.ls)<1e-8||wrap(b.ls-min.ls)>d+1e-6)continue;for(let j=0;j<ws.length;j++)if(ws[j]){const dm=b.ice[j]-a.ice[j];if(dm>1e-5){time+=ws[j]*DT;positiveMass+=ws[j]*dm;count++;}else if(dm<0)negativeMass+=ws[j]*dm;}}
 // CSV year wrap usually inside growth interval in north or south. Use one periodic
 // closing→opening step if selected; annual drift separately measured, no forecast.
 const a=rows.at(-1),b=rows[0];if(wrap(b.ls-min.ls)>1e-8&&wrap(b.ls-min.ls)<=d+1e-6){for(let j=0;j<ws.length;j++)if(ws[j]){const dm=b.ice[j]-a.ice[j];if(dm>1e-5){time+=ws[j]*DT;positiveMass+=ws[j]*dm;count++;}else if(dm<0)negativeMass+=ws[j]*dm;}}
 return {positiveAreaTimeM2s:time,positiveBandDays:count,grossGrowthKg:positiveMass,grossMeltKg:-negativeMass,netGrowthKg:positiveMass+negativeMass};
}
export function capComparison(rows,t){
 const ws=t.hemisphere==='S'?weights(-90,-t.poleward):weights(t.poleward,90),mass=r=>sum(r.ice.map((m,i)=>m*ws[i])),p=stats(rows,mass),peak=rows[p.maxDay-1];
 // The summer zero plateau can contain many equal minima; choose the LAST
 // minimum before the seasonal peak in cyclic chronological order, not an
 // arbitrary zero at the beginning of the file.
 const min=rows.filter(r=>Math.abs(mass(r)-p.min)<1).reduce((a,b)=>wrap(peak.ls-a.ls)<=wrap(peak.ls-b.ls)?a:b);
 const baseline=p.min,amplitude=p.amplitude,target=t.massE15*1e15,delta=amplitude-target;
 const window=degWindow(rows,t.ls-7.5,t.ls+7.5),matched=mean(window.map(mass))-baseline;
 const support=areaTime(rows,ws,min,peak),totalArea=sum(ws),n=degWindow(rows,min.ls,peak.ls).length;
 // Explicit broad 100–130° Ls HEND seasonal >1e15 duration bracket. Fixed
 // symmetric 100/130 preceding reported max; no latitude coverage assertion.
 const days100=degWindow(rows,t.ls-100,t.ls).length,days130=degWindow(rows,t.ls-130,t.ls).length;
 return {...t,maskAreaM2:totalArea,peakE15:p.max/1e15,peakLs:p.maxLs,minimumE15:baseline/1e15,minimumLs:min.ls,annualAmplitudeE15:amplitude/1e15,meanE15:p.mean/1e15,matched15DegMeanE15:matched/1e15,matchedWindowDays:window.length,matchedPeakOffsetDeg:ad(p.maxLs,t.ls),differenceE15:delta/1e15,latentEquivalentJ:delta*L,wholePlanetAnnualEquivalentWm2:delta*L/(AREA*DT*rows.length),support,activeDepositionFluxEquivalentWm2:support.positiveAreaTimeM2s?delta*L/support.positiveAreaTimeM2s:null,fullMaskWindowDays:[days100,days130],fullMaskWindowEquivalentWm2:[days100,days130].map(d=>delta*L/(totalArea*d*DT)),minToPeakDays:n};
}
function beltStats(rows,t){const [lo,hi]=t.southLatBounds,ws=weights(-hi,-lo),col=r=>sum(r.ice.map((m,i)=>m*ws[i]))/sum(ws),s=stats(rows,col),w=t.peakLs?degWindow(rows,t.peakLs[0]-7.5,t.peakLs[1]+7.5):null;return {...t,model:{...s,meanAtObservedPeakWindowKgM2:w?mean(w.map(col)):null},withinBroadObservedMaxRange:s.max>=Math.min(...t.colDensityKgM2)*(1-t.relativeError)&&s.max<=Math.max(...t.colDensityKgM2)*(1+t.relativeError)};}
// Mean orbital anomaly measured from perihelion. For a common fixed Ls
// coordinate, subtract epoch mean anomaly determined from NASA RP1349 Ls.
export function meanAnomaly(ls){const nu=(ls-251)*RAD,e=.0934,ee=2*Math.atan2(Math.sqrt(1-e)*Math.sin(nu/2),Math.sqrt(1+e)*Math.cos(nu/2));return ee-e*Math.sin(ee);}
export function projected(r,l){
 // Uniform mass/area in each band and spherical surface; normalized coefficients
 // from mass times Legendre moment. Atmosphere contribution separated by
 // Genova using Mars-GRAM; compare frost alone; loading response not modeled.
 return (R/RG)**l/MM/Math.sqrt(2*l+1)*sum(bands.map((b,i)=>r.ice[i]*(AREA/2)*(PInt(l,b.v)-PInt(l,b.u))))*1e9;
}
function gravity(rows){
 const epoch=meanAnomaly(ELS),t=rows.map(r=>meanAnomaly(r.ls)-epoch),series=[2,3].map(l=>rows.map(r=>projected(r,l)));
 const doFits=coeff=>Object.fromEntries([2,3].map((l,i)=>['C'+l+'0',coeff['C'+l+'0'].map(o=>{
 const A=2*mean(series[i].map((v,j)=>v*Math.cos(o.k*t[j]))),B=2*mean(series[i].map((v,j)=>v*Math.sin(o.k*t[j]))),am=Math.hypot(A,B),obsAm=Math.hypot(o.A,o.B);
 const lower=Math.hypot(Math.max(0,Math.abs(o.A)-2*o.sigmaA),Math.max(0,Math.abs(o.B)-2*o.sigmaB)),upper=Math.hypot(Math.abs(o.A)+2*o.sigmaA,Math.abs(o.B)+2*o.sigmaB);
 return {...o,modelA:A,modelB:B,modelAmplitude:am,obsAmplitude:obsAm,obs2SigmaBoxAmplitude:[lower,upper],amplitudeWithin2SigmaBox:am>=lower&&am<=upper,formalVectorNormSigma:Math.hypot((A-o.A)/o.sigmaA,(B-o.B)/o.sigmaB),phaseDifferenceDeg:ad(Math.atan2(B,A)/RAD,Math.atan2(o.B,o.A)/RAD)};})]));
 // Point mass inversion matches Genova eq8 (unnormalized C20/30; normalize by sqrt(2l+1)).
 const points=['N','S'].map((h,i)=>stats(rows,r=>MM/2*1e-9*(projected(r,2)*Math.sqrt(5)+(i?-1:1)*projected(r,3)*Math.sqrt(7))));
 return {fitUnits:'normalized Cbar ×1e9',epochLs:ELS,description:'Surface frost alone, spherical uniform bands, near-R reference correction; Table4 amplitude only (its epoch not independently confirmed), Table3 global solution C30 phase and amplitude using Eq3 epoch; C20 global known unstable. Do not use formal vector errors as calibrated inference without covariance/elastic loading.',table4AmplitudeFit:doFits(obs.gravity.coefficients),table3GlobalFit:doFits(obs.gravity.table3.coefficients),pointMassEquivalent:points};
}
const vfile=path.join(project,'docs/research/Q-10/carbon/vl_avep.dat'),vraw=fs.readFileSync(vfile),vsha=sha(vraw);
if(vsha!=='6307b96c1a211b36b5d9001a5efeeb1b6ab4407e06f95aa18d667c38c52acd30')throw Error('Viking source hash');
const vrows=vraw.toString().trim().split(/\r?\n/).map(x=>x.trim().split(/\s+/));
const median=a=>{const x=[...a].sort((a,b)=>a-b);return x.length%2?x[x.length>>1]:(x[x.length/2-1]+x[x.length/2])/2;};
const vb=Object.fromEntries([2,3].map(y=>[y,Array.from({length:36},(_,i)=>{const a=vrows.filter(v=>v[0]==='VL1'&&+v[1]===y&&+v[2]>=i*10&&+v[2]<(i+1)*10&&+v[4]>0&&v[16]==='BB'&&+v[8]>=0&&+v[8]<=6&&(y===2?+v[15]>=0&&+v[15]<=.001:+v[15]===-.999999));return {n:a.length,p:a.length>=5?median(a.map(v=>+v[4])):null};})]));
export function pressure(rows){
 const mb=Array.from({length:36},(_,i)=>{const a=rows.filter(r=>Math.floor(r.ls/10)===i);return median(a.map(r=>r.p));});
 function calc(year){
 const valid=mb.map((p,i)=>Number.isFinite(p)&&vb[year][i].p!==null?i:-1).filter(i=>i>=0);
 const obs=valid.map(i=>vb[year][i].p),m=valid.map(i=>mb[i]),normalize=x=>x.map(v=>v/mean(x));
 const o=normalize(obs),x=normalize(m),range=v=>Math.max(...v)-Math.min(...v);
 if(valid.length<15)return {n:valid.length,pass:false,insufficientCoverage:true};
 const corr=sum(x.map((v,i)=>(v-1)*(o[i]-1)))/Math.sqrt(sum(x.map(v=>(v-1)**2))*sum(o.map(v=>(v-1)**2)));
 const mx=x.indexOf(Math.min(...x)),mo=o.indexOf(Math.min(...o)),rmse=Math.sqrt(mean(x.map((v,i)=>(v-o[i])**2)));
 return {n:valid.length,normalizedRMSE:rmse,correlation:corr,modelRelativeRange:range(x),obsRelativeRange:range(o),modelMinimumLs:valid[mx]*10+5,obsMinimumLs:valid[mo]*10+5,pass:corr>=.85&&ad(valid[mx]*10+5,valid[mo]*10+5)<=15&&Math.abs(range(x)-range(o))<=.06,bins:valid.map((q,i)=>({ls:q*10+5,n:vb[year][q].n,observed:obs[i],normObservation:o[i],normModel:x[i]}))};
 }
 return {sourceSHA:vsha,reference:'VL1 year2 BB bit errors≤.001 max gap≤6hr; year3 unknown bit errors(-.999999) explicitly separate sensitivity, other flags identical; 10° median bins n≥5; each normalized on available same bins; no absolute pressure/site scale fit.',primaryYear2:calc(2),sensitivityYear3UnknownBitQuality:calc(3)};
}
export function diagnose(r){
 const {rows,digest}=r,whole=rows.map(x=>x.p*KG+sum(x.ice.map((m,j)=>m*bands[j].area))),range=Math.max(...whole)-Math.min(...whole);
 return {sourceSHA:digest,rows:rows.length,totalMassE15Average:mean(whole)/1e15,massRangeKgFromRoundedCSV:range,massRangeMbar:range/KG,allBandMinMax:bands.map((b,j)=>({...b,minimumKgM2:Math.min(...rows.map(r=>r.ice[j])),maximumKgM2:Math.max(...rows.map(r=>r.ice[j]))})),caps:obs.capTargets.map(t=>capComparison(rows,t)),belts:obs.beltTargets.map(t=>beltStats(rows,t)),gravity:gravity(rows),holdoutPressure:pressure(rows)};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 let files={Q13:process.env.Q13_CSV??find([path.join(project,'docs/research/Q-13/carbon/spectral.csv'),path.join(here,'../mars-q13-carbon/spectral.csv')]),Q15:process.env.Q15_CSV??find([path.join(project,'docs/research/Q-15/carbon/verticalSW.csv'),path.join(here,'../mars-q15-carbon/verticalSW.csv')])};
 if(process.env.Q16_CSV)files.Q16=process.env.Q16_CSV;
 console.log(JSON.stringify({constants,observationsSHA:sha(fs.readFileSync(path.join(here,'observations.json'))),results:Object.fromEntries(Object.entries(files).map(([k,f])=>[k,diagnose(loadCSV(f,expected[k]))]))},null,2));
}
