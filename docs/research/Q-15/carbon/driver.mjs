// Q14 observational scoring driver derived from pinned Q14 driver SHA fe33c68bbe55cfbe009f386c2b5383f7752081cc1e2b68da8224beb504cd5491. Adds independently diagnosable solar partition, same scores.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {project,Q11,init3,step3,replaceAir3,state3} from './solver.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),q11base=path.join(project,'docs/research/Q-11/carbon'),q11=await import(pathToFileURL(path.join(q11base,'run.mjs')).href);
const {mola,canonicalQ,reference,spec}=q11,{G,KG,DAY,YEAR,A,L,CP,TR,sumQ,caps,pp}=Q11;
const frozen=path.join(project,'docs/research/frozen-v8'),api=async f=>import(pathToFileURL(path.join(frozen,'src',f)).href);
const {openAtmosphere,stepAtmosphere}=await api('atmosphere.js'),{v6Escape}=await api('species-escape.js');
const mean=x=>x.reduce((a,b)=>a+b,0)/x.length,range=x=>[Math.min(...x),Math.max(...x)],med=x=>{let a=[...x].sort((a,b)=>a-b);return a.length%2?a[a.length>>1]:(a[a.length/2]+a[a.length/2-1])/2;},ad=(a,b)=>Math.abs((a-b+540)%360-180),rmse=(a,b)=>Math.sqrt(mean(a.map((x,i)=>(x-b[i])**2))),scale=a=>(Math.max(...a)-Math.min(...a))/mean(a);
const bins=(rows,fn)=>Array.from({length:36},(_,i)=>{let a=rows.filter(z=>Math.floor(z.ls/10)===i).map(fn);return a.length>=3?med(a):null;});
const pressraw=fs.readFileSync(path.join(project,'docs/research/Q-10/carbon/vl_avep.dat'),'utf8'),station=pressraw.trim().split(/\r?\n/).map(x=>x.trim().split(/\s+/)).filter(v=>v[0]==='VL2'&&+v[1]===2&&+v[4]>0&&v[16]==='BB'&&+v[15]>=0&&+v[15]<=.001).map(v=>({ls:+v[2],p:+v[4]})),obsP=bins(station,r=>r.p);
const obsIR=JSON.parse(fs.readFileSync(path.join(project,'docs/research/Q-11/energy/modern-control.json'),'utf8')),vtemp=JSON.parse(fs.readFileSync(path.join(q11base,'viking-temperature.json'),'utf8'));
export const roPrior=['3135c15a.tps','5091l4ba.tps'].map(file=>{
 const lines=fs.readFileSync(path.join(q11base,file),'utf8').trim().split(/\r?\n/).filter(z=>z.trim()),h=lines[0].split(','),z=lines.slice(1).map(l=>l.split(',').map(Number)),ps=+h[16],pHead=z[0][4],last=z.at(-1),d=[...z.map(r=>[r[4],r[6]])];
 const p=[...d.map(r=>r[0]/ps)],v=d.map(r=>r[1]);let lower=0,upper=0;
 const pts=[[1,v[0]],...p.map((x,j)=>[x,v[j]]),[0,v.at(-1)]];
 for(let i=1;i<pts.length;i++){const [hi,tH]=pts[i-1],[lo,tL]=pts[i];if(hi<=lo)continue;
 const cut=(a,b)=>{if(b<=a)return 0;const f=x=>tL+(tH-tL)*(x-lo)/(hi-lo);return (b-a)*(f(a)+f(b))/2;};upper+=cut(lo,Math.min(hi,.5));lower+=cut(Math.max(lo,.5),hi);}
 return {file,ls:+h[13],lat:+h[7],LT:+h[20],psPa:ps,obs:[2*lower,2*upper],columnT:lower+upper,coverage:(pHead-last[4])/ps};
});
function pressureScore(ours){const i=obsP.map((v,i)=>v!==null&&ours[i]!==null?i:-1).filter(i=>i>=0),x=i.map(j=>ours[j]),y=i.map(j=>obsP[j]),mx=mean(x),my=mean(y);
 const cov=mean(x.map((v,j)=>(v-mx)*(y[j]-my))),corr=cov/Math.sqrt(mean(x.map(v=>(v-mx)**2))*mean(y.map(v=>(v-my)**2))),visible=i.filter(i=>i>=9&&i<=19),a=visible.reduce((j,i)=>ours[j]<ours[i]?j:i),b=visible.reduce((j,i)=>obsP[j]<obsP[i]?j:i);
 const out={validBins:i.length,corr,modelMinimum:a*10+5,measuredMinimum:b*10+5,modelRelativeRange:scale(x),obsRelativeRange:scale(y)};out.pass=corr>=.85&&ad(out.modelMinimum,out.measuredMinimum)<=15&&Math.abs(out.modelRelativeRange-out.obsRelativeRange)<=.06;return out;}
const mcsPath=path.join(project,'docs/research/Q-12/energy/mcs-profiles.json');const mcs=mcsPath?JSON.parse(fs.readFileSync(mcsPath,'utf8')):null;
const dust=(vis,weights=[.5,.5],irScale=1)=>({vis,ir:1.66*vis/2.6*irScale,ssa:.93,g:.65,weights});
const cloud=(vis)=>({vis,ir:vis*.18,ssa:.98,g:.8,weights:[.1,.9]});
export const cases={
 verticalOnly:{legacySW:.08},
 clearPhysical:{legacySW:null},
 dustLow:{legacySW:null,dust:dust(.2)},
 dustOrdinary:{legacySW:null,dust:dust(.5)},
 dustHigh:{legacySW:null,dust:dust(.7)},
 elevatedDust:{legacySW:null,dust:dust(.5,[.2,.8])},
 cloudThin:{legacySW:null,dust:dust(.2),cloud:cloud(.1)},
 cloudThick:{legacySW:null,dust:dust(.2),cloud:cloud(.5)}
};
export function physicalState(s){return {day:s.day,ix:s.ix,q:{...s.q},ground:s.cols.map(c=>({T:Array.from(c.T),m:c.m})),air:s.layer.map(c=>Array.from(c))};}
export function attachState(s,opening){const a=opening.state??opening;s.day=a.day;s.ix=a.ix;s.q={...a.q};s.capP=sumQ(s.q);s.cols.forEach((c,i)=>{for(let j=0;j<c.T.length;j++)c.T[j]=a.ground[i].T[j];c.m=a.ground[i].m;});s.layer.forEach((c,i)=>c.set(a.air[i]));s.air.set(a.air.map(mean));if(opening.solarCache)s.solarCache=opening.solarCache;}
export function warmState(cfg,years=4){const s=init3(mola,{...canonicalQ,co2:2.83e16/KG},{...cfg,orbit:'modern'});for(let i=0;i<years*YEAR/s.c.dt;i++)step3(s);const state=physicalState(s);return{state,sha256:createHash('sha256').update(JSON.stringify(state)).digest('hex'),solarCache:s.solarCache,years};}
export function modern(cfg={},csv=null,{years=12,opening=null}={}){
 const s=init3(mola,{...canonicalQ,co2:2.83e16/KG},{...cfg,orbit:'modern'}),rows=[];
 if(opening)attachState(s,opening);
 let lastBegin=null;
 for(let j=0;j<years*YEAR/s.c.dt;j++){
  if(j===(years-1)*YEAR/s.c.dt)lastBegin=physicalState(s);
  const ls=step3(s);if(j<(years-1)*YEAR/s.c.dt)continue;
 const ci=caps(s),dist=[0,0];for(let i=0;i<s.N;i++){let b=s.bands[i],h=b.lat>0?0:1,edge=h?73:75;const lo=Math.min(Math.abs(b.lo),Math.abs(b.hi)),hi=Math.max(Math.abs(b.lo),Math.abs(b.hi)),r=Math.PI/180;
 if(lo<edge)dist[h]+=s.cols[i].m*b.w*.0371*(Math.sin(Math.min(edge,hi)*r)-Math.sin(lo*r))/(Math.sin(hi*r)-Math.sin(lo*r));}
 rows.push({ls,ci,p:sumQ(s.q),dist,SW:Array.from(s.lastSWBand),ASR:Array.from(s.lastASRBand),incoming:Array.from(s.lastIncomingBand),sunPartition:s.lastSWAbsorbedBand.map(x=>Array.from(x)),ground:s.cols.map(c=>c.T[0]),air:s.layer.map(c=>Array.from(c)),ice:s.cols.map(c=>c.m),F:s.lastFlux,olr:Array.from(s.lastBand)});
 }
 const cPeak=[0,1].map(i=>{let r=rows.reduce((z,n)=>z.ci[i]>n.ci[i]?z:n);return {peakE15:r.ci[i]*KG/1e15,ls:r.ls,portionEquatorward:r.dist[i]/r.ci[i]};});
 const pressure=pressureScore(bins(rows,r=>r.p)),latI=l=>Math.max(0,Math.min(s.N-1,Math.floor((l+90)/180*s.N))),near=ls=>rows.reduce((a,b)=>ad(a.ls,ls)<ad(b.ls,ls)?a:b);
 const ro=roPrior.map(a=>{let r=near(a.ls),T=r.air[latI(a.lat)],col=mean(T);return {...a,model:T,columnModel:col,deltaK:col-a.columnT};}),roRMSE=rmse(ro.map(v=>v.columnModel),ro.map(v=>v.columnT));
 const viking={};for(const [station,obs] of Object.entries(vtemp.stations)){let la=station.startsWith('VL1')?22.27:47.67,m=bins(rows,z=>z.air[latI(la)][0]),a=obs.map(r=>m[Math.floor(r[0]/10)]),b=obs.map(r=>r[2]);viking[station]={n:b.length,rmse:rmse(a,b),bias:mean(a.map((x,i)=>x-b[i]))};}
 const season=Array.from({length:4},(_,q)=>s.bands.map((g,i)=>mean(rows.filter(r=>Math.floor(r.ls/90)===q).map(r=>r.olr[i])))),interp=(v,l)=>{let i=s.bands.findIndex(g=>g.lat>=l);if(i===0)return v[0];if(i<0)return v.at(-1);let f=(l-s.bands[i-1].lat)/(s.bands[i].lat-s.bands[i-1].lat);return v[i-1]*(1-f)+v[i]*f;};
 const IRrows=obsIR.rows.map(r=>({lat:r[0],obs:r.slice(1,5),mod:season.map(v=>interp(v,r[0]))})),OLRhold=rmse(IRrows.flatMap(r=>r.mod.slice(2)),IRrows.flatMap(r=>r.obs.slice(2))),OLRglobal=mean(rows.map(r=>r.F.olr)),ASR=mean(rows.map(r=>r.F.absorbed));
 const mcsRows=(mcs??[]).map(obs=>{let r=near(obs.ls),i=latI(obs.lat),pLocal=r.p*100*s.bands[i].pFactor;if(obs.pPa>pLocal)return null;return {...obs,localPsPa:pLocal,model:r.air[i][obs.pPa>pLocal*.5?0:1]};}).filter(Boolean),mcsHold=mcsRows.filter(r=>r.ls>=180);
 const mcsScore=mcsRows.length?{total:mcs.length,eligible:mcsRows.length,heldout:mcsHold.length,rmse:rmse(mcsRows.map(r=>r.model),mcsRows.map(r=>r.mean2LT)),heldoutRMSE:rmse(mcsHold.map(r=>r.model),mcsHold.map(r=>r.mean2LT)),rows:mcsRows,note:'MCS day/night average and point pressure vs model layer mass-mean; pressure mapped with local Ps; diagnostic'}:null;
 const areaMean=x=>mean([s.bands.reduce((a,g,i)=>a+g.w*x[i],0)]),globalMean=key=>mean(rows.map(r=>areaMean(r[key]))),solar={incoming:globalMean('incoming'),reflected:globalMean('SW'),absorbed:globalMean('ASR')};solar.bond=solar.reflected/solar.incoming;
 const sunBins=Array.from({length:36},(_,j)=>{const a=rows.filter(r=>Math.floor(r.ls/10)===j);return{lsCenter:5+10*j,bands:s.bands.map((g,i)=>{const I=mean(a.map(r=>r.incoming[i])),R=mean(a.map(r=>r.SW[i])),S=mean(a.map(r=>r.ASR[i]));return{lat:g.lat,w:g.w,incoming:I,reflected:R,absorbed:S,ratio:I>1e-8?R/I:null};})};});
 const partition=keys=>[0,1,2].map(n=>mean(keys.map(r=>areaMean(r.sunPartition.map(v=>v[n])))));
 const solarPartition={global:partition(rows),seasons:Array.from({length:4},(_,q)=>partition(rows.filter(r=>Math.floor(r.ls/90)===q))),order:['surface','lower','upper']};
 const solarSeasons=Array.from({length:4},(_,q)=>{const a=rows.filter(r=>Math.floor(r.ls/90)===q);let I=mean(a.map(r=>areaMean(r.incoming))),R=mean(a.map(r=>areaMean(r.SW))),S=mean(a.map(r=>areaMean(r.ASR)));return{ls:[q*90,(q+1)*90],incoming:I,reflected:R,absorbed:S,bond:R/I};});
  const latent=range(rows.map(r=>r.F.latentCO2Wm2)),gates={pressure:pressure.pass,south:Math.abs(cPeak[1].peakE15-6.6)<=.6&&ad(cPeak[1].ls,160)<=15,north:Math.abs(cPeak[0].peakE15-3.5)<=.875&&ad(cPeak[0].ls,340)<=20,mola:cPeak.every(v=>v.portionEquatorward>.5),annualOLR:Math.abs(OLRglobal-111.7)<=2.4,regionalOLR:OLRhold<=10,previousRO:roRMSE<=20,closure:s.maxClosure<.1&&s.maxME<1e-8};
 if(csv){const header=['model_day','midstep_Ls_deg','PdryMbar',...s.bands.flatMap(b=>['groundK','lowerK','upperK','CO2iceKgM2'].map(k=>k+'_'+b.lo+'_'+b.hi))];const arr=rows.map((r,j)=>[j+1,r.ls,r.p,...s.bands.flatMap((b,i)=>[r.ground[i],...r.air[i],r.ice[i]])].map(x=>Number(x).toFixed(6)).join(','));fs.writeFileSync(csv,header.join(',')+'\n'+arr.join('\n')+'\n');}
 const drift={pressureMbar:sumQ(s.q)-sumQ(lastBegin.q),capMbar:caps(s).reduce((a,b)=>a+b,0)-s.bands.reduce((a,g,i)=>a+g.w*.0371*lastBegin.ground[i].m,0),
 maxOpeningClosingGroundK:Math.max(...s.cols.map((c,i)=>Math.abs(c.T[0]-lastBegin.ground[i].T[0]))),
 maxOpeningClosingAirK:Math.max(...s.layer.flatMap((lv,i)=>Array.from(lv).map((v,j)=>Math.abs(v-lastBegin.air[i][j]))))};
 return {cfg,years,openingDigest:opening?.sha256??null,openingSpinYears:opening?.years??0,drift,cPeak,pressure,ro,roRMSE,viking,mcsScore,OLRhold,OLRglobal,ASR,solar,solarPartition,solarFallbackFraction:s.solarInputEnergy?s.solarFallbackEnergy/s.solarInputEnergy:0,solarSeasons,sunBins,latent,gates,IRrows,energy:{maxClosure:s.maxClosure,maxLocal:s.maxLocal,maxMass:s.maxME,maxTransport:s.maxDNet,maxSens:s.maxSensFlux,maxFrost:s.maxFrostMismatch,maxUnstableThetaK:s.maxUnstableK,spectralEvaluated:s.spectralEvaluated??0,spectralPClamped:s.spectralPClamped??0,spectralTClamped:s.spectralTClamped??0}};
}
