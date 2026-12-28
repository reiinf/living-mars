import fs from 'node:fs';import path from 'node:path';import {gunzipSync} from 'node:zlib';import {fileURLToPath,pathToFileURL} from 'node:url';
import {project,sha,A,G,BARS,W,ws,kc,expectedSHA} from './reference.mjs';
const here=path.dirname(fileURLToPath(import.meta.url));
const file=path.join(here,'reference.json.gz'),raw=fs.readFileSync(file);
if(sha(raw)!=='c096788c104fff865426fd87d16c654e836bc8b9aa517f54c69b283021941a7f')throw Error('wrong Q17 reference');
export const reference=JSON.parse(gunzipSync(raw));
if(reference.csvSHA256!==expectedSHA)throw Error('wrong Q15 reference digest');
const vikingRaw=fs.readFileSync(path.join(project,'docs/research/Q-10/carbon/vl_avep.dat'));
if(sha(vikingRaw)!=='6307b96c1a211b36b5d9001a5efeeb1b6ab4407e06f95aa18d667c38c52acd30')throw Error('Viking digest');
const obs=JSON.parse(fs.readFileSync(path.join(project,'docs/research/Q-16/audit/observations.json')));
const sv=vikingRaw.toString().trim().split(/\r?\n/).map(x=>x.trim().split(/\s+/));
const sum=a=>a.reduce((z,x)=>z+x,0),mean=a=>sum(a)/a.length;
const rnd=(x,p=6)=>x===null?null:typeof x==='number'&&Number.isFinite(x)?+x.toFixed(p):x;
const rad=Math.PI/180, wrap=a=>(a%360+360)%360, ad=(x,y)=>Math.abs(wrap(x-y+180)-180);
const median=a=>{const s=[...a].sort((a,b)=>a-b);return s.length%2?s[s.length>>1]:(s[(s.length>>1)-1]+s[s.length>>1])/2;};
const vl=Array.from({length:36},(_,b)=>{let r=sv.filter(v=>v[0]==='VL1'&&+v[1]===2&&Math.floor(+v[2]/10)===b&&+v[4]>0&&v[16]==='BB'&&+v[8]>=0&&+v[8]<=6&&+v[15]>=0&&+v[15]<=.001);return r.length>=5?median(r.map(v=>+v[4])):null;});
export function projectedPressure(p,ls){
 const valid=vl.map((x,i)=>x===null?-1:i).filter(i=>i>=0);
 const mod=valid.map(j=>median(p.filter((_,i)=>Math.floor(ls[i]/10)===j))),o=valid.map(j=>vl[j]);
 const m=mod.map(x=>x/mean(mod)),v=o.map(x=>x/mean(o));
 const corr=sum(m.map((x,i)=>(x-1)*(v[i]-1)))/Math.sqrt(sum(m.map(x=>(x-1)**2))*sum(v.map(x=>(x-1)**2)));
 const range=v=>Math.max(...v)-Math.min(...v);
 const trough=p=>valid[p.indexOf(Math.min(...p))]*10+5,t=ad(trough(m),trough(v));
 return {n:valid.length,normalizedRMSE:Math.sqrt(mean(m.map((x,i)=>(x-v[i])**2))),correlation:corr,modelRelativeRange:range(m),obsRelativeRange:range(v),modelMinimumLs:trough(m),obsMinimumLs:trough(v),pass:corr>=.85&&t<=15&&Math.abs(range(m)-range(v))<=.06};
}
const meanAnomaly=ls=>{const nu=(ls-251)*rad,e=.0934,E=2*Math.atan2(Math.sqrt(1-e)*Math.sin(nu/2),Math.sqrt(1+e)*Math.cos(nu/2));return E-e*Math.sin(E);};
export function harmonics(series,ls){
 const t=ls.map(x=>meanAnomaly(x)-meanAnomaly(274.1));return obs.gravity.table3.coefficients.C30.slice(0,2).map(o=>{const a=2*mean(series.map((x,i)=>x*Math.cos(t[i]*o.k))),b=2*mean(series.map((x,i)=>x*Math.sin(t[i]*o.k)));
 return {harmonic:o.k,A:a,B:b,obsA:o.A,obsB:o.B,amplitude:Math.hypot(a,b),obsAmplitude:Math.hypot(o.A,o.B),phaseErrorDeg:ad(Math.atan2(b,a)/rad,Math.atan2(o.B,o.A)/rad)};});
}
const near=(x,ls)=>ls.reduce((a,b,i)=>ad(x,b)<ad(x,ls[a])?i:a,0);
const run20=(x,i)=>mean(Array.from({length:20},(_,k)=>x[(i-9+k+x.length)%x.length]));
export const peak=(x,ls)=>{let im=0;for(let i=1;i<x.length;i++)if(x[i]>x[im])im=i;return {value:x[im],ls:ls[im],day:im+1};};
const sample=(x,ls,target)=>{const i=near(target,ls);return {target,midLs:ls[i],day:i+1,value:x[i],mean20days:run20(x,i)};};
const absDist=(x,a,b)=>x<a?a-x:x>b?x-b:0;
const wt=ws.map(x=>x/W);
export function diagnoseMeans(b0,b1){
 const rr=reference.rows,ls=rr.map(x=>x[1]);
 if(b0.length!==687||b1.length!==687||[...b0,...b1].some(v=>!Number.isFinite(v)||v<0))throw Error('invalid daily belt masses');
 const belt=b0.map((v,i)=>wt[0]*v+wt[1]*b1[i]);
 const bmin=Math.min(...belt),an=belt.map(x=>x-bmin),am20=an.map((x,i)=>run20(an,i));
 const cap=belt.map((x,i)=>rr[i][5]+W*A*x/1e15),pc=b0.map((v,i)=>rr[i][2]-G/100*(ws[0]*(v-rr[i][3])+ws[1]*(b1[i]-rr[i][4])));
 const c3=b0.map((v,i)=>rr[i][6]+kc[6]*(v-rr[i][3])+kc[7]*(b1[i]-rr[i][4]));
 const rm=peak(an,ls),rm20=peak(am20,ls);
 const ob=[{orbit:'FOY',ls:145,target:164},{orbit:'SOY',ls:135,target:171}].map(o=>{const s=sample(an,ls,o.ls);return {...o,modelNearest:s.value,model20Day:s.mean20days,mean20AbsoluteError:Math.abs(s.mean20days-o.target),within12pct20:Math.abs(s.mean20days-o.target)<=.12*o.target};});
 return {areaM2:W*A,spatialYearMinimumKgM2:bmin,peakOfAreaMeanAnomalyKgM2:rm,peak20DayAreaMeanAnomalyKgM2:rm20,distanceToBroadObservedPeakInterval:absDist(rm20.value,164*.88,171*1.12),matchedPublishedPeakBins:ob,
 southern50IntegratedE15:{nearestLs160:sample(cap,ls,160),annualPeak:peak(cap,ls),unchanged60InteriorAt160:sample(rr.map(r=>r[5]),ls,160),unchanged60InteriorAt166:sample(rr.map(r=>r[5]),ls,166),upperTarget7p2AllowsFringeKgM2:(7.2-rr[near(160,ls)][5])*1e15/(W*A)},
 projectedDryPressureMbar:{min:Math.min(...pc),max:Math.max(...pc),maxAbsoluteDeltaFromPrescribed:Math.max(...pc.map((x,i)=>Math.abs(x-rr[i][2]))),viking1Year2:projectedPressure(pc,ls)},
 projectedC30_times1e9:harmonics(c3,ls),originalExternalAtmosphereNotRecoupled:true,actualPressureFitNotChanged:true};
}
export function geometryCheck(ss){
 if(!Array.isArray(ss)||ss.length!==24)throw Error('expect 24 sectors');const g=[[],[]];const keys=new Set();
 for(const [i,s] of ss.entries()){
 const b=s.bandIndex;if(![6,7].includes(b))throw Error('unexpected Q15 band id '+b);
 if(!Number.isFinite(s.weight)||Math.abs(s.weight-ws[b-6]/12)>1e-10)throw Error('non-spherical sector weight');
 if(!Number.isFinite(s.lonEastDeg))throw Error('longitude not finite');const k=b+':'+wrap(s.lonEastDeg);
 if(keys.has(k))throw Error('duplicate spatial support');keys.add(k);g[b-6].push(i);
 }
 if(g.some(a=>a.length!==12))throw Error('unbalanced bands');
 for(const a of g){let l=a.map(i=>wrap(ss[i].lonEastDeg)).sort((x,y)=>x-y);if(l.some((x,i)=>Math.abs(wrap(l[(i+1)%12]-x)-30)>1e-8))throw Error('longitude spacing');}
 return g;
}
export function analyzeCases(data){
 const rr=reference.rows,ls=rr.map(x=>x[1]),ss=data.sectors,g=geometryCheck(ss);if(data.Ls.length!==687||data.Ls.some((s,i)=>ad(s,ls[i])>1e-5))throw Error('season or chronology mismatch');
 const control=diagnoseMeans(rr.map(x=>x[3]),rr.map(x=>x[4]));
 const result={Q15:control},dyn={};
 for(const [id,c] of Object.entries(data.cases)){
 const m=c.m;if(!Array.isArray(m)||m.length!==687||m.some(row=>!Array.isArray(row)||row.length!==24||row.some(v=>!Number.isFinite(v)||v<0)))throw Error(id+' invalid physical mass');
 const raw=g.map(ix=>m.map(row=>sum(ix.map(i=>row[i]*ss[i].weight))/sum(ix.map(i=>ss[i].weight))));
 const z=diagnoseMeans(...raw);
 let h=Math.max(...m.map(row=>Math.max(...g.map(ix=>Math.max(...ix.map(j=>row[j]))-Math.min(...ix.map(j=>row[j]))))));
 const meanOfPeaks=sum(ss.map((s,i)=>s.weight/W*Math.max(...m.map(row=>row[i]))));
 z.distribution={maxIntraBeltLonSpreadKgM2:h,areaWeightedMeanOfSectorMaximaKgM2:meanOfPeaks,peakOfAreaMeanKgM2:z.peakOfAreaMeanAnomalyKgM2.value+z.spatialYearMinimumKgM2};
 if(meanOfPeaks+1e-8<z.distribution.peakOfAreaMeanKgM2)throw Error('invalid convexity');
 result[id]=z;dyn[id]=raw;
 }
 const diff=(a,b)=>{if(!result[a]||!result[b])return null;let x=result[a],y=result[b];return {peak20DayDelta:x.peak20DayAreaMeanAnomalyKgM2.value-y.peak20DayAreaMeanAnomalyKgM2.value,
 matchedFOYAbsoluteErrorDelta:x.matchedPublishedPeakBins[0].mean20AbsoluteError-y.matchedPublishedPeakBins[0].mean20AbsoluteError,matchedSOYAbsoluteErrorDelta:x.matchedPublishedPeakBins[1].mean20AbsoluteError-y.matchedPublishedPeakBins[1].mean20AbsoluteError,
 vikingProjectedRMSEDelta:x.projectedDryPressureMbar.viking1Year2.normalizedRMSE-y.projectedDryPressureMbar.viking1Year2.normalizedRMSE};};
 return {Q15SourceSHA:expectedSHA,modelEndUse:'Instantaneous 86400-s/model-day end, not 15 LT optical detection. 20-day window nearest nominal phase, rounded Ls from original Q15; exact Odyssey acquisition dates/footprint not convolved. All pressure and global moments candidate outputs are conditional replacements within fixed Q15 exterior. C30 longitude-blind within each belt.',metrics:result,attribution:{C0minusQ15:diff('C0','Q15'),C1minusC0:diff('C1','C0'),C2minusC0:diff('C2','C0'),C3minusC1:diff('C3','C1'),CmeanMinusC1:diff('Cmean','C1'),C3minusCmean:diff('C3','Cmean'),C3minusC2:diff('C3','C2'),C3minusC0:diff('C3','C0')}};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const f=process.argv[2];if(!f){let r=reference.rows;console.log(JSON.stringify(diagnoseMeans(r.map(x=>x[3]),r.map(x=>x[4])),null,2));}else{
 const data=JSON.parse(gunzipSync(fs.readFileSync(f)));console.log(JSON.stringify(analyzeCases(data),null,2));}
}
