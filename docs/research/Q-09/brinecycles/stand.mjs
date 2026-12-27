// Q09-W finite surface lab, independent of living timeline.
// Exact pinned VII observations captured directly from createWorld.sample.
// All masses refer to the SAME local model square metre.
import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path';
export const PINS=Object.freeze({
 world:'fb088a9ba2aa981c5ca3d2aa80f9f9c66141cd9dcbfd46d36f87fe9e92c81361',
 clock:'07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f',
 phase:'nacl-genesis-v1 / bodnar-1993',epoch:'2026-12-25T17:18:24.945Z',rate:30
});
const makeFrame=(utc,age,ice,liquid,vapor,t,p,pv,aw)=>Object.freeze({utc,age,ice,liquid,vapor,t,p,pv,aw,
 pore:Math.min(liquid,2.2),exposed:Math.max(0,liquid-2.2),coverage:Math.max(0,liquid-2.2)/18,salt:.24,dissolved:.24,dryMol:45,capacityJ:950000,poreCapacity:2.2});
export const FRAMES=Object.freeze({
 now:makeFrame('2026-12-27T21:29:43.000Z',65.23543576388889,22.25561142246046,1.7256410559720596,.01874752156748786,-8.445738947388937,115.05080386348496,2.600465510444387,.918989801914702),
 firstFuture:makeFrame('2026-12-28T01:18:24.945Z',70,21.771922483896617,2.2058289420489134,.022248574054480375,-6.466415033843938,120.19747405481785,3.2105970252832168,.9377750064229693),
 thresholdFuture:makeFrame('2026-12-28T05:18:24.945Z',75,21.322507310658235,2.6527648871037814,.024727802237988365,-5.3156233285148495,125.65327585964334,3.7192627137218097,.9487737225376082)
});
// Canonical VII (Bodnar 1993, equation 1). Same domain & equilibrium as
// src/nacl-liquidus.js of the pinned world; standalone regression for replay.
const frac=d=>d*(1.78+d*(-.0442+.000557*d))/100;
export const MAX_WT=frac(21.2);
export function meltPoint(l,s){
 if(!s)return 0;const w=s/(s+l);if(w>=MAX_WT)return -21.2;
 let d=21.2*w/MAX_WT;
 for(let k=0;k<8;k++){const next=Math.max(0,Math.min(21.2,d-(frac(d)-w)*100/(1.78+d*(-.0884+.001671*d))));
 if(Math.abs(next-d)<1e-13)return -next;d=next;}return -d;
}
const LF=334000,LS=2834000,LV=LS-LF,CP=2400,CPS=850,RV=461.5,M=.01801528,SIGMA=5.670374419e-8,CL=273.15,DAY=86400,SOL=88775,WET=1e-6;
function equilibrate(w,h,C,s){
 const can=q=>{const t=(h-LF*q)/C;return t>=0||t>=-21.2&&s>0&&s/(s+q)>=frac(-t);};
 if(!can(0))return 0;if(can(w))return w;
 let lo=0,hi=w;for(let i=0;i<55;i++){const m=(lo+hi)/2;if(can(m))lo=m;else hi=m;}return (lo+hi)/2;
}
const sat=(t,L)=>6.11657*Math.exp(L/RV*(1/273.16-1/(t+CL)));
export function incidence(age,t){
 const elapsed=age*DAY+t,r=Math.PI/180,lon=(-118-360*(elapsed/SOL-Math.floor(elapsed/SOL)))*r,
 lat=25.2*Math.sin(2*Math.PI*elapsed/(687*DAY)+Math.asin(12/25.2))*r;
 return Math.sin(-42.4*r)*Math.sin(lat)+Math.cos(-42.4*r)*Math.cos(lat)*Math.cos(70.5*r-lon);
}
export const OPTIONS=Object.freeze({sols:4,stepS:30,wetArea:.01,trapArea:.01,skinDepth:.015,volC:1e6,bedG:5,
 solarTransmission:.65,albedo:.25,emissivity:.97,skyK:240,trapSunFraction:.1,massTransfer:.001,airMixPerHour:1,sourceVaporShare:.5});
export const CASES=Object.freeze({sealed:{massTransfer:0,airMixPerHour:0},baseline:{},noSun:{solarTransmission:0,skyK:210},
 coldSky:{skyK:210},warmSky:{skyK:255},stagnant:{airMixPerHour:0},thinPatch:{wetArea:.02},compactPatch:{wetArea:.0025},
 hindered:{massTransfer:.0001},ventilated:{massTransfer:.003},finiteDrierLocalAir:{sourceVaporShare:.1},
 noBedLink:{bedG:0},coupledBed:{bedG:20},shallowSkin:{skinDepth:.003}});
export function run(f,options={}){
 const p={...OPTIONS,...options};
 if(!Object.keys(options).every(k=>k in OPTIONS)||Object.values(p).some(x=>!Number.isFinite(x)||x<0)||
 !(p.sols>0&&p.sols<=30&&p.stepS>=1&&p.stepS<=300&&p.wetArea>0&&p.trapArea>0&&p.wetArea+p.trapArea<=1&&p.skinDepth>0&&p.volC>0&&p.emissivity<=1&&p.albedo<=1&&p.solarTransmission<=1&&p.trapSunFraction<=1&&p.sourceVaporShare<=1&&p.skyK>=130&&p.skyK<=330&&p.massTransfer<=.03&&p.bedG<=200))throw Error('Invalid options');
 for(const k of ['age','ice','liquid','vapor','salt','dissolved','pore','exposed','p','dryMol','capacityJ','poreCapacity'])
 if(!Number.isFinite(f[k])||f[k]<0)throw Error('Invalid frame '+k);
 if(!Number.isFinite(f.t)||f.p<=0||f.t< -143||f.t>35||Math.abs(f.liquid-f.pore-f.exposed)>1e-9||f.dissolved>f.salt||f.dryMol<=0)throw Error('Invalid frame');
 const saltIn=(l,s)=>Math.min(s,l*MAX_WT/(1-MAX_WT));
 const sw=f.liquid?f.dissolved*f.exposed/f.liquid:0;
 const choose=donor=>{
  const A=donor?p.wetArea:p.trapArea,skinC=A*p.skinDepth*p.volC,w=donor?f.exposed:0,s=donor?sw:0,v=f.vapor*(donor?p.sourceVaporShare:1-p.sourceVaporShare),C=skinC+CP*(w+v)+CPS*s;
  return {A,skinC,w,s,v,C,H:C*f.t+LF*w+LS*v,l:w,t:f.t,dryMol:f.dryMol/2,tagC:w,tagV:0};
 };
 const wet=choose(true),trap=choose(false),cells=[wet,trap];
 const Cb=f.capacityJ-wet.C-trap.C;if(Cb<=0)throw Error('Insufficient original heat capacity');
 // Bed shares originals, phases may change, mass contact is sealed; any surplus above
 // effective capacity is diagnosed, never used as additional feed in this pulse experiment.
 const bed={C:Cb,T:f.t,H:Cb*f.t+LF*f.pore,ice:f.ice,pore:f.pore,s:f.salt-sw,maxOverflow:0};
 function ub(){const w=bed.ice+bed.pore;bed.pore=equilibrate(w,bed.H,bed.C,bed.s);bed.ice=w-bed.pore;
 bed.T=(bed.H-LF*bed.pore)/bed.C;bed.maxOverflow=Math.max(bed.maxOverflow,bed.pore-f.poreCapacity);}
 function up(c){c.C=c.skinC+CP*(c.w+c.v)+CPS*c.s;c.l=equilibrate(c.w,c.H-LS*c.v,c.C,c.s);c.t=(c.H-LS*c.v-LF*c.l)/c.C;
 if(!(c.t+CL>=130&&c.t+CL<=330))throw Error('Temperature range');}
 const snap=c=>({liquid:c.l,ice:c.w-c.l,v:c.v,tempC:c.t,salt:c.s,dissolvedSalt:saltIn(c.l,c.s),solidSalt:c.s-saltIn(c.l,c.s),taggedCond:c.tagC,taggedV:c.tagV});
 const total=()=>({water:bed.ice+bed.pore+wet.w+trap.w+wet.v+trap.v,salt:bed.s+wet.s+trap.s,energy:bed.H+wet.H+trap.H,tag:wet.tagC+trap.tagC+wet.tagV+trap.tagV});
 const initial={wet:snap(wet),trap:snap(trap),bed:{...bed}},base=total();
 const F={evap:0,subl:0,dew:0,frost:0,sunJ:0,skyJ:0,irJ:0,bedToWetJ:0,bedToTrapJ:0,tagVaporToTrapKg:0,netVaporToTrapKg:0};
 const residual=()=>{const q=total();return {water:q.water-base.water,salt:q.salt-base.salt,energy:q.energy-base.energy-F.sunJ-F.skyJ+F.irJ,tag:q.tag-base.tag};};
 function phase(c,dt){
  if(!p.massTransfer)return;
  // Ice saturation for a frozen/dry patch, liquid saturation × aw for wet one.
  // Deliquescence of dry salts alone is deliberately not simulated.
  const wet=c.l>1e-15,aw=wet?Math.exp(-LF/RV*(1/(CL+meltPoint(c.l,c.s))-1/CL)):1,eq=sat(c.t,wet?LV:LS)*aw;
  if(eq>=f.p)throw Error('Boiling unresolved');
  const pv=f.p*c.v/(c.v+M*c.dryMol),target=c.dryMol*M*eq/(f.p-eq);
  const raw=p.massTransfer*c.A*(eq-pv)*100/(RV*(c.t+CL))*dt;
  const dm=raw>0?Math.min(raw,Math.max(0,target-c.v),wet?c.l:c.w-c.l):Math.max(raw,Math.min(0,target-c.v),-c.v);
  if(!dm)return;
  if(dm>0){const tag=dm*(c.w?c.tagC/c.w:0);c.tagC-=tag;c.tagV+=tag;F[wet?'evap':'subl']+=dm;}
  else{const tag=-dm*(c.v?c.tagV/c.v:0);c.tagV-=tag;c.tagC+=tag;F[wet?'dew':'frost']-=dm;}
  c.w-=dm;c.v+=dm;up(c);
 }
 function mix(dt){
  const n=wet.dryMol,m=trap.dryMol,d=(wet.v/n-trap.v/m)/(1/n+1/m)*(-Math.expm1(-p.airMixPerHour*dt/3600));
  if(!d)return;const a=d>0?wet:trap,b=d>0?trap:wet,x=Math.abs(d),h=x*(LS+CP*a.t),tag=x*(a.v?a.tagV/a.v:0);
  a.v-=x;a.H-=h;a.tagV-=tag;b.v+=x;b.H+=h;b.tagV+=tag;F.netVaporToTrapKg+=d;F.tagVaporToTrapKg+=Math.sign(d)*tag;up(a);up(b);
 }
 function heat(c,dt,I,i){
  const sun=c.A*586.2*p.solarTransmission*(1-p.albedo)*Math.max(0,I)*(i?p.trapSunFraction:1)*dt,
   sky=c.A*p.emissivity*SIGMA*p.skyK**4*dt,ir=c.A*p.emissivity*SIGMA*(c.t+CL)**4*dt;
  c.H+=sun+sky-ir;F.sunJ+=sun;F.skyJ+=sky;F.irJ+=ir;up(c);
  const eff=c.C*bed.C/(c.C+bed.C),q=(bed.T-c.t)*eff*(-Math.expm1(-p.bedG*c.A*dt/eff));
  bed.H-=q;c.H+=q;F[i?'bedToTrapJ':'bedToWetJ']+=q;ub();up(c);
 }
 const nights=[],intervals=[],sols=[],maxError={water:0,salt:0,energy:0,tag:0};
 let t=0,start=wet.l>=WET?0:null,night=null,peak=0,tmin=wet.t,tmax=wet.t;
 let minL=wet.l,maxL=wet.l;
 const tagged=()=>wet.w?wet.l*wet.tagC/wet.w:0;
 for(let sol=0;sol<p.sols;sol++){
  const end=Math.min((sol+1)*SOL,p.sols*SOL);
  while(t<end-1e-8){const dt=Math.min(p.stepS,end-t),I=incidence(f.age,t+dt/2),dark=I<=0;
   if(dark&&!night)night={startHours:t/3600,completeStart:t>0,minLiquidKg:wet.l,minTaggedLiquidKg:tagged(),startLiquidKg:wet.l};
   if(!dark&&night){night.endHours=t/3600;night.endLiquidKg=wet.l;night.complete=night.completeStart;
    night.survived=night.complete?night.minLiquidKg>=WET:null;night.initialWaterSurvived=night.complete?night.minTaggedLiquidKg>=WET:null;nights.push(night);night=null;}
   for(let i=0;i<2;i++){heat(cells[i],dt,I,i);phase(cells[i],dt);}mix(dt);t+=dt;
   tmin=Math.min(tmin,wet.t);tmax=Math.max(tmax,wet.t);peak=Math.max(peak,wet.s-saltIn(wet.l,wet.s));
   minL=Math.min(minL,wet.l);maxL=Math.max(maxL,wet.l);
   if(night){night.minLiquidKg=Math.min(night.minLiquidKg,wet.l);night.minTaggedLiquidKg=Math.min(night.minTaggedLiquidKg,tagged());}
   if(start===null&&wet.l>=WET)start=t;
   if(start!==null&&wet.l<WET){intervals.push({fromHours:start/3600,toHours:t/3600,hours:(t-start)/3600});start=null;}
   const r=residual();for(const k in r)maxError[k]=Math.max(maxError[k],Math.abs(r[k]));
  }
  sols.push({elapsedSols:t/SOL,minLiquidKg:minL,maxLiquidKg:maxL,wet:snap(wet),trap:snap(trap),bedTempC:bed.T});minL=maxL=wet.l;
 }
 if(night){night.complete=false;night.endHours=t/3600;night.endLiquidKg=wet.l;night.survived=night.initialWaterSurvived=null;nights.push(night);}
 if(start!==null)intervals.push({fromHours:start/3600,toHours:t/3600,hours:(t-start)/3600});
 return {initial,final:{wet:snap(wet),trap:snap(trap),bed:{...bed}},flux:F,nights,intervals,sols,peakSolidSalt:peak,temperatureRangeC:[tmin,tmax],maxError,residual:residual(),initialTotals:base,finalTotals:total()};
}
function summary(r){
 const n=r.nights.filter(x=>x.complete),a=r.final;
 return {finalWaterG:1000*a.wet.liquid,finalIceG:1000*a.wet.ice,saltG:1000*a.wet.salt,solidSaltG:1000*a.wet.solidSalt,
 peakSolidG:1000*r.peakSolidSalt,trapIceG:1000*a.trap.ice,trapTaggedG:1000*a.trap.taggedCond,
 taggedInAirG:1000*(a.wet.taggedV+a.trap.taggedV),vaporKg:a.wet.v+a.trap.v,nightCount:n.length,liquidNights:n.filter(x=>x.survived).length,
 taggedNights:n.filter(x=>x.initialWaterSurvived).length,minNightLiquidG:n.length?1000*Math.min(...n.map(x=>x.minLiquidKg)):null,
 wetHours:r.intervals.reduce((s,x)=>s+x.hours,0),wetIntervals:r.intervals,temperatureRangeC:r.temperatureRangeC,bedExcessG:1000*a.bed.maxOverflow,
 flux:r.flux,residual:r.maxError};
}
export function analyze(){
 const cases=Object.fromEntries(Object.entries(FRAMES).map(([time,f])=>[time,Object.fromEntries(Object.entries(CASES).map(([k,opt])=>[k,summary(run(f,opt))]))]));
 const convergence=Object.fromEntries(['baseline','coldSky','ventilated','thinPatch'].map(k=>[k,[120,60,30,15].map(stepS=>{
  const r=summary(run(FRAMES.firstFuture,{...CASES[k],stepS}));return {stepS,finalWaterG:r.finalWaterG,trapIceG:r.trapIceG,
   trapTaggedG:r.trapTaggedG,wetHours:r.wetHours,energyNetJ:r.flux.sunJ+r.flux.skyJ-r.flux.irJ,residual:r.residual};})]));
 return {schema:1,stage:'VII',pins:PINS,reference:FRAMES.now.utc,frames:FRAMES,defaults:OPTIONS,cases,convergence,
  result:{actualNightSurvival:null,decision:'Research GO; canonical NO-GO',reason:'Unknown sky radiation, surface composition/geometry, moisture and thermal contact.'}};
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url){
 const x=process.argv[2] in FRAMES?run(FRAMES[process.argv[2]],CASES[process.argv[3]]??{}):analyze();
 process.stdout.write(JSON.stringify(x,(k,v)=>typeof v==='number'?Number(v.toPrecision(10)):v,2)+'\n');
}
