/** Research-only sub-daily replay of the finite V6 hydrological column.
 * No global heating, matter addition, new event/biology or weather display import.
 * Energy J per entire 1m² scenario; heat flux W; masses kg. */
import {existsSync, readFileSync} from 'node:fs';
import {resolve,dirname} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
const here=dirname(fileURLToPath(import.meta.url));
const root=[process.env.LIVING_MARS_ROOT,resolve(here,'../../Q-07/living-mars'),resolve(here,'../living-mars'),resolve(here,'../../../..')].find(x=>x&&existsSync(resolve(x,'src/world.js')));
if(!root) throw Error('Set LIVING_MARS_ROOT for canonical 0.9.13 source');
const importFile=x=>import(pathToFileURL(resolve(root,x)));
const {createWorld,DAY,SITES}=await importFile('src/world.js');
const {HYDROLOGY_SITES,stepHydrology}=await importFile('src/hydrology.js');
export {SITES,HYDROLOGY_SITES};
export const K=Object.freeze({day:86400,sol:88775,year:686.9726*86400,s0:586.2,e:.0934,tilt:25.19,lsPeri:251,sigma:5.670374419e-8,LF:334000,LS:2834000});
const rad=Math.PI/180,tau=2*Math.PI;
const frac=x=>x-Math.floor(x);
const mod=x=>x-tau*Math.round(x/tau);
const LS0=Math.asin(Math.sin(12*rad)/Math.sin(K.tilt*rad)),peri=K.lsPeri*rad;
const E0=2*Math.atan2(Math.sqrt(1-K.e)*Math.sin((LS0-peri)/2),Math.sqrt(1+K.e)*Math.cos((LS0-peri)/2));
const M0=E0-K.e*Math.sin(E0);
export function insolation(t,lat,lon){
 // Keep the existing model epoch mean-Sun longitude (-118°) and declination +12°.
 // True solar distance and declination use an explicitly assumed Kepler orbit;
 // sidereal orbital orientation and equation of time are NOT fitted to a real date.
 const m=mod(M0+tau*t/K.year);let E=m;
 for(let i=0;i<5;i++)E-=(E-K.e*Math.sin(E)-m)/(1-K.e*Math.cos(E));
 const ls=mod(Math.atan2(Math.sqrt(1-K.e**2)*Math.sin(E),Math.cos(E)-K.e)+peri);
 const dec=Math.asin(Math.sin(K.tilt*rad)*Math.sin(ls)),h=(lon+118)*rad+tau*frac(t/K.sol),a=lat*rad;
 const mu=Math.sin(a)*Math.sin(dec)+Math.cos(a)*Math.cos(dec)*Math.cos(h);
 const localTime=((12+24*h/tau)%24+24)%24;
 return {toa:K.s0/(1-K.e*Math.cos(E))**2*Math.max(0,mu),mu,localTime,ls,normal:K.s0/(1-K.e*Math.cos(E))**2};
}
const file=x=>readFileSync(resolve(root,x));
const stock=x=>({ice:x.ice,liquid:x.liquid,vapor:x.vapor,groundTempC:x.groundTempC});
export function canonical(end=2274){
 const spec=JSON.parse(file('data/world.json'));
 if(spec.chapters.length!==1||spec.chapters[0].engine!=='climate-v6'||spec.historyRevision!=='resolved-genesis-v1')throw Error('Only unified V6 genesis replay supported');
 const w=createWorld(spec),frames=[];
 for(let day=0;day<=end;day++){
  const z=w.sample(w.epoch+day*DAY);
  frames.push({day,pressure:z.pressure,temp:z.temp,co2Ratio:z.atmosphere.diagnostics.species.co2.partialMbar/z.pressure,heat:z.geology.heat,
   sites:z.hydrology.sites.map((s,i)=>({...stock(s),p:s.diagnostics.localPressureMbar,pco2:s.diagnostics.localPressureMbar*z.atmosphere.diagnostics.species.co2.partialMbar/z.pressure,
    q:s.energy.boundaryHeatMJ*1e6,target:z.daily.regions[i].localTemp,exposed:s.diagnostics.exposedLiquidKgM2,
    stable:s.diagnostics.bulkCanRetainLiquid,flows:s.flows}))});
 }
 const sha256=Object.fromEntries(['data/world.json','src/world.js','src/hydrology.js','src/hydroclimate.js','src/airclimate.js','src/atmosphere.js','src/species-escape.js'].map(x=>[x,createHash('sha256').update(file(x)).digest('hex')]));
 return {frames,meta:{epoch:spec.epoch,revision:spec.historyRevision,engine:'climate-v6',sha256}};
}
export const DEFAULT=Object.freeze({layout:'buried',budget:'prescribed',gamma:270,alpha:3.93e-8,albedo:.25,transmission:.65,emissivity:.95,sensible:2,waterCp:2100,burialFactor:1,solarScale:1});
const nn=x=>Number.isFinite(x)&&x>=0;
export function parameters(site,over={}){
 const b=HYDROLOGY_SITES[site],p={...DEFAULT,...over};
 if(!b||!['buried','shallow','whole'].includes(p.layout)||!['prescribed','contact'].includes(p.budget)
 || ![p.gamma,p.alpha,p.burialFactor].every(x=>nn(x)&&x>0)
 || ![p.albedo,p.transmission,p.emissivity,p.solarScale].every(x=>nn(x)&&x<=1)
 || ![p.sensible,p.waterCp].every(nn)) throw RangeError('parameters');
 const C=b.heatCapacityMJ*1e6,omega=tau/K.sol,depth=Math.sqrt(p.alpha*K.sol/Math.PI);
 // Effective heat storage amplitude of a daily wave; NOT an independently added heat capacity.
 const drySkin=p.gamma/Math.sqrt(omega);
 const Cs=p.layout==='whole'?C:drySkin+(p.layout==='shallow'?p.waterCp*b.iceKgM2:0);
 if(Cs<=0||Cs>C||(Cs===C&&p.layout!=='whole'))throw RangeError('capacity partition');
 const Cd=C-Cs,k=p.gamma*Math.sqrt(p.alpha),G=p.layout==='whole'?0:k/(depth*p.burialFactor);
 const Cwet=p.layout==='buried'?Cd:Cs;
 // Retain original single finite brine and vapor parcel; phase engine's capacity
 // is now ONLY its assigned layer. Other layer carries the remainder of C.
 return Object.freeze({...p,site,b,C,Cs,Cd,Cwet,G,k,depth,omega});
}
const clone=s=>({wet:{...s.wet},dryT:s.dryT});
export function init(p,opening){
 return {wet:stock(opening),dryT:opening.groundTempC};
}
export function thermal(p,s){
 const Ts=p.layout==='buried'?s.dryT:s.wet.groundTempC;
 const Td=p.layout==='buried'?s.wet.groundTempC:p.layout==='shallow'?s.dryT:Ts;
 return {Ts,Td,Tbulk:(p.Cs*Ts+p.Cd*Td)/p.C};
}
export function energy(p,s){
 const {Ts,Td}=thermal(p,s);
 return p.Cs*Ts+p.Cd*Td+K.LF*s.wet.liquid+K.LS*s.wet.vapor;
}
export function water(s){return s.wet.ice+s.wet.liquid+s.wet.vapor;}
/** Pressure-aware screen, not an actual CO2 phase model. Kieffer 2013 low-p approximation;
 * NIST/Giauque-Egan high-p fit valid 154.26..195.89 K. Null if out of domain. */
function co2Frost(pPa){
 if(!(pPa>0))return null;
 const lo=3182.48/(27.9546-Math.log(pPa));
 const hi=3.494+1301.679/(6.81228-Math.log10(pPa/1e5));
 if(lo>=135&&lo<155)return lo-273.15;
 if(hi>=154.26&&hi<=195.89)return hi-273.15;
 return null;
}
export function fractionForStep(f,dt){
 if(!nn(f)||f>1||!(dt>0&&dt<=K.day))throw RangeError('duration');
 return f===1?1:-Math.expm1(dt/K.day*Math.log1p(-f));
}
const radLoss=(p,Ts)=>p.emissivity*K.sigma*(Ts+273.15)**4+p.sensible*(Ts+273.15);
/** One substep. Solar anomaly is budgeted below; IR and sensible term mean
 * have explicitly subtracted references; neither is an absolute climate flux.
 * Qcontact goes to wet bulk? No: enters lower layer, or the one-layer control.
 * Conduction is exactly equal/opposite; phase exchange and enthalpy remain local.
 */
export function advance(p,s,x,dt){
 if(!(dt>0&&dt<=K.day)||![x.qbase,x.sw,x.swRef,x.radRef,x.pressure,x.pco2].every(Number.isFinite)||x.pressure<=0)throw RangeError('advance');
 const before=energy(p,s),tw=thermal(p,s),oldMass=water(s);
 const lw=p.emissivity*K.sigma*(tw.Ts+273.15)**4,sh=p.sensible*(tw.Ts+273.15);
 const radOut=lw+sh,qSun=x.sw-x.swRef,qRad=x.radRef-radOut;
 const qSkin=(qSun+qRad)*dt,qDeep=x.qbase*dt;
 let Ts=tw.Ts+qSkin/p.Cs,Td=p.Cd>0?tw.Td+qDeep/p.Cd:Ts;
 if(!p.Cd)Ts=Td=Ts+qDeep/p.Cs;
 const Ceff=p.Cd>0?1/(1/p.Cs+1/p.Cd):0;
 // Conservative analytic sensible equilibration; phase correction below
 // makes this an operator split, hence explicit convergence checks.
 const conduction=Ceff?(Ts-Td)*Ceff*(-Math.expm1(-p.G*dt/Ceff)):0;
 if(p.Cd>0){Ts-=conduction/p.Cs;Td+=conduction/p.Cd;}
 const groundTempC=p.layout==='buried'?Td:Ts;
 if(groundTempC<-163.15||groundTempC>58.85||Ts<-163.15||Ts>58.85)throw RangeError('outside declared 110..332K phase/skin domain '+JSON.stringify({Ts,Td}));
 // Pass duration-scaled exchange. Canonical hard-boiling relaxation remains
 // endpoint projection and is separately flagged; no 86400 s heater invoked.
 const xh=stepHydrology({...s.wet,groundTempC},{siteId:p.site,localTempC:groundTempC,pressureMbar:x.pressure},
  {heatCapacityMJ:p.Cwet/1e6,conductanceWPerK:0,vaporExchangeFraction:fractionForStep(p.b.vaporExchangeFraction,dt)});
 const after={wet:xh.state,dryT:p.layout==='buried'?Ts:p.layout==='shallow'?Td:xh.state.groundTempC};
 const th=thermal(p,after),frost=co2Frost(x.pco2*100);
 return {state:after,flows:xh.flows,stable:xh.diagnostics.bulkCanRetainLiquid,exposed:xh.diagnostics.exposedLiquidKgM2,
  co2Margin:frost===null?null:Math.min(th.Ts,tw.Ts)-frost,
  ledger:{baseInJ:Math.max(qDeep,0),baseOutJ:Math.max(-qDeep,0),solarAbsorbedJ:x.sw*dt,solarMeanDebitedJ:x.swRef*dt,
   dampingReferenceJ:x.radRef*dt,thermalRadiationTermJ:lw*dt,sensibleTermJ:sh*dt,
   anomalyInJ:Math.max(qSkin,0),anomalyOutJ:Math.max(-qSkin,0),skinToDeepJ:Math.max(conduction,0),deepToSkinJ:Math.max(-conduction,0),
   latentJ:K.LF*(after.wet.liquid-s.wet.liquid)+K.LS*(after.wet.vapor-s.wet.vapor),
   latentDemandJ:K.LF*xh.flows.melt+K.LS*xh.flows.sublimation+(K.LS-K.LF)*xh.flows.evaporation,
   latentReleaseJ:K.LF*xh.flows.freeze+K.LS*xh.flows.deposition+(K.LS-K.LF)*xh.flows.condensation,
   netJ:qSkin+qDeep,closureJ:energy(p,after)-before-(qSkin+qDeep),waterClosureKg:water(after)-oldMass}};
}
function basis(p,s,frame,geo){
 return p.budget==='prescribed'?frame.q:(p.C*(frame.target-thermal(p,s).Tbulk)*(-Math.expm1(-p.b.conductanceWPerK*K.day/p.C)));
}
function durationCross(a,b,threshold=1e-6){
 if(a>=threshold&&b>=threshold)return 1;
 if(a<threshold&&b<threshold)return 0;
 const t=(threshold-a)/(b-a);return b>=threshold?1-t:t;
}
const add=(a,b)=>{for(const [k,v] of Object.entries(b))a[k]=(a[k]??0)+v;};
function metrics(){return {minSkin:Infinity,maxSkin:-Infinity,minHydro:Infinity,maxHydro:-Infinity,minLiquid:Infinity,maxLiquid:0,minVapor:Infinity,maxVapor:0,minCO2Margin:Infinity,
 liquidSeconds:0,liquidStableSeconds:0,daylightSeconds:0,liquidDaylightSeconds:0,darkSeconds:0,liquidDarkSeconds:0,openSeconds:0,co2PotentialSeconds:0,co2UnknownSeconds:0,meltKg:0,freezeKg:0,sublimationKg:0,depositionKg:0,evaporationKg:0,condensationKg:0,energy:{},intervals:0,firstLiquidAt:null};}
function ingest(m,z,p,old,dt,t,daylight){
 const {Ts}=thermal(p,z.state),l=z.state.wet.liquid,ex=z.exposed;
 // Include both ends; a crossing time is linearly interpolated and converged,
 // NOT claimed accurate to fractional seconds through a discontinuous quench.
 const ts0=thermal(p,old).Ts;
 m.minSkin=Math.min(m.minSkin,ts0,Ts);m.maxSkin=Math.max(m.maxSkin,ts0,Ts);
 m.minHydro=Math.min(m.minHydro,old.wet.groundTempC,z.state.wet.groundTempC);m.maxHydro=Math.max(m.maxHydro,old.wet.groundTempC,z.state.wet.groundTempC);
 m.minLiquid=Math.min(m.minLiquid,old.wet.liquid,l);m.maxLiquid=Math.max(m.maxLiquid,old.wet.liquid,l);
 m.minVapor=Math.min(m.minVapor,old.wet.vapor,z.state.wet.vapor);m.maxVapor=Math.max(m.maxVapor,old.wet.vapor,z.state.wet.vapor);
 const f=durationCross(old.wet.liquid,l),open0=Math.max(0,old.wet.liquid-p.b.poreRetentionKgM2);
 m.liquidSeconds+=dt*f;
 if(daylight){m.daylightSeconds+=dt;m.liquidDaylightSeconds+=dt*f;}else{m.darkSeconds+=dt;m.liquidDarkSeconds+=dt*f;}
 if(z.stable)m.liquidStableSeconds+=dt*f;
 m.openSeconds+=dt*durationCross(open0,ex);
 if(z.co2Margin!==null){m.minCO2Margin=Math.min(m.minCO2Margin,z.co2Margin);if(z.co2Margin<0)m.co2PotentialSeconds+=dt;}else m.co2UnknownSeconds+=dt;
 if(m.firstLiquidAt===null&&f>0){m.firstLiquidAt=t+(old.wet.liquid>=1e-6?0:dt*(1-f));}
 for(const [k,v] of Object.entries(z.flows))m[k+'Kg']+=v;
 add(m.energy,z.ledger);m.intervals++;return m;
}
function geometry(geo,day,n,p){
 const dt=K.day/n,t0=day*K.day;
 const geometry=Array.from({length:n},(_,i)=>insolation(t0+(i+.5)*dt,geo.lat,geo.lon));
 const a=geometry.map(x=>x.toa*p.solarScale*(1-p.albedo)*p.transmission);
 const mean=a.reduce((s,x)=>s+x,0)/n;
 return {dt,a,mean,geometry};
}
/** Daily integral of solar-anomaly plus recentered thermal exchange is zero.
 * The daily reference is a boundary-condition Lagrange multiplier, NOT a
 * measured IR source. Re-solve the same day when choosing it; no copy of water
 * or energy carries between trial runs. Exact old endpoint at layout whole,
 * zero anomaly, dt=86400 (one-step canonical verification).
 */
export function integrateDay(p,opening,geo,day,frame,next,n,trace=false){
 if(!Number.isInteger(n)||n<1||n>5760)throw RangeError('number of substeps');
 const {dt,a,mean,geometry:orbits}=geometry(geo,day,n,p),qbase=basis(p,opening,frame,geo)/K.day;
 const p0=frame.p,p1=next.p,pc0=frame.pco2,pc1=next.pco2;
 function trial(ref,collect){
  let s=clone(opening),net=0,all=collect?metrics():null,steps=collect&&trace?[]:null;
  for(let i=0;i<n;i++){
   const f=(i+1)/n,pressure=p0+(p1-p0)*f,pco2=pc0+(pc1-pc0)*f;
   const z=advance(p,s,{qbase,sw:a[i],swRef:mean,radRef:ref,pressure,pco2},dt);
   net+=z.ledger.netJ-qbase*dt;
   if(collect)ingest(all,z,p,s,dt,day*K.day+i*dt,orbits[i].mu>0);
   if(steps)steps.push({age:day+f,solarTime:insolation((day+f)*K.day,geo.lat,geo.lon).localTime,skinC:thermal(p,z.state).Ts,hydroC:z.state.wet.groundTempC,...z.state.wet,stable:z.stable,abovePoreKg:z.exposed,pressure,co2Margin:z.co2Margin});
   s=z.state;
  }return {state:s,net,metrics:all,...(steps?{steps}:{})};
 }
 let ref0=radLoss(p,thermal(p,opening).Ts);
 let x0=trial(ref0,false),ref=ref0,err=x0.net;
 // Secant solve for the actual integrated external anomaly on this day.
 // No iteration changes already-converged days or the global V6 forcing.
 if(Math.abs(err)>1e-4){
  let prev=ref0,prevErr=err; ref=ref0-err/K.day;
  for(let i=0;i<24;i++){
   err=trial(ref,false).net;
   if(Math.abs(err)<=1e-4)break;
   if(err===prevErr)throw Error('singular daily reference');
   const nr=ref-err*(ref-prev)/(err-prevErr);
   prev=ref;prevErr=err;ref=nr;
  }
 }
 if(Math.abs(err)>1e-4)throw Error('daily reference failed '+[day,ref,err]);
 const out=trial(ref,true);
 return {...out,ref,rawSWMeanW:mean,qbaseJ:qbase*K.day,modelAnomalyJ:out.net};
}
function union(m,z){
 for(const [k,v] of Object.entries(z)){
  if(k.startsWith('min'))m[k]=Math.min(m[k],v);
  else if(k.startsWith('max'))m[k]=Math.max(m[k],v);
  else if(k==='energy')add(m.energy,v);
  else if(k==='firstLiquidAt'){if(m[k]===null)m[k]=v;}
  else m[k]+=v;
 }
}
export function run({frames,index,start=0,end,substeps=48,options={},windows=[[0,end]],traceDays=[]}){
 const geo=SITES[index],p=parameters(geo.id,options),s0=init(p,frames[start].sites[index]);
 let s=s0;
 const period=windows.map(([a,b])=>({start:a,end:b,metrics:metrics()}));
 const daily=[],trace={};
 for(let d=start;d<end;d++){
  const f=frames[d].sites[index],nx=frames[d+1].sites[index],z=integrateDay(p,s,geo,d,f,nx,substeps,traceDays.includes(d));
  if(z.steps)trace[d]=z.steps;
  for(const w of period)if(d>=w.start&&d<w.end)union(w.metrics,z.metrics);
  daily.push({day:d+1,endLiquid:z.state.wet.liquid,endIce:z.state.wet.ice,endVapor:z.state.wet.vapor,energy:energy(p,z.state),
   peakLiquid:z.metrics.maxLiquid,minLiquid:z.metrics.minLiquid,liquidHours:z.metrics.liquidSeconds/3600,stableHours:z.metrics.liquidStableSeconds/3600,
   openHours:z.metrics.openSeconds/3600,skinMin:z.metrics.minSkin,skinMax:z.metrics.maxSkin,
   hydroMin:z.metrics.minHydro,hydroMax:z.metrics.maxHydro,co2Hours:z.metrics.co2PotentialSeconds/3600,
   swMean:z.rawSWMeanW,anomalyJ:z.modelAnomalyJ,baseJ:z.qbaseJ,referenceW:z.ref});
  s=z.state;
 }
 const whole=period.find(w=>w.start===start&&w.end===end);
 const net=whole?.metrics.energy.netJ;
 return {site:geo.id,start,end,substeps,parameters:p,initial:s0,final:s,energyDeltaJ:energy(p,s)-energy(p,s0),waterDeltaKg:water(s)-water(s0),
  integratedClosureJ:net===undefined?null:energy(p,s)-energy(p,s0)-net,
  periods:period,daily,trace};
}
