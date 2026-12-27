// Q09 decision audit (no live model modifications). Node ≥20, no npm dependencies.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
const here=path.dirname(fileURLToPath(import.meta.url));
const find=(env,rel,scratch,check)=>[process.env[env],path.join(here,'..',rel),path.join(here,'..',scratch)].find(x=>x&&fs.existsSync(path.join(x,check)));
const root=[process.env.LIVING_MARS_ROOT,path.resolve(here,'../../frozen-v7'),path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-0916')].find(x=>x&&fs.existsSync(path.join(x,'data/world.json')));
assert.ok(root,'set LIVING_MARS_ROOT');
const brine=find('Q09_BRINE','brine-cycles','mars-next-brinecycles','stand.mjs')??find('Q09_BRINE','brinecycles','mars-next-brinecycles','stand.mjs');
const redox=find('Q09_REDOX','redox','mars-next-redox','redox.mjs');
const radiation=find('Q09_RADIATION','radiation','mars-next-radiation2','results.json')??find('Q09_RADIATION','radiation2','mars-next-radiation2','results.json');
const rd=(p,f)=>fs.readFileSync(path.join(p,f)),json=(p,f)=>JSON.parse(rd(p,f)),sha=b=>createHash('sha256').update(b).digest('hex');
const load=(p,f)=>import(pathToFileURL(path.join(p,f)));
const near=(x,y,t=1e-10)=>assert.ok(Number.isFinite(x)&&Math.abs(x-y)<=t,`${x} != ${y} ± ${t}`);
const worldSha='fb088a9ba2aa981c5ca3d2aa80f9f9c66141cd9dcbfd46d36f87fe9e92c81361';
assert.equal(sha(rd(root,'data/world.json')),worldSha);assert.equal(sha(rd(root,'data/observation-clock.json')),'07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f');
const {createWorld,DAY,SITES}=await load(root,'src/world.js'),{createObservationClock}=await load(root,'src/observation-clock.js'),{HYDROLOGY_SITES}=await load(root,'src/hydrology.js');
const w=createWorld(json(root,'data/world.json')),clock=createObservationClock(w.epoch,json(root,'data/observation-clock.json')),i=SITES.findIndex(s=>s.id==='hellas'),hp=HYDROLOGY_SITES.hellas;
const report={schema:1,worldSha,engine:sha(rd(root,'src/world.js'))};
{
 const {FRAMES,run,CASES}=await load(brine,'stand.mjs');
 const liquidus=t=>0.0178*t-0.000442*t*t+0.00000557*t*t*t;
 for(const f of Object.values(FRAMES)){
  const t=clock.modelAtUtc(Date.parse(f.utc)),s=w.sample(t),x=s.hydrology.sites[i],d=x.diagnostics;
  near(s.age,f.age);near(x.liquid,f.liquid);near(x.ice,f.ice);near(x.vapor,f.vapor);near(x.groundTempC,f.t);near(f.exposed,d.exposedLiquidKgM2);near(f.salt,d.saltTotal);near(f.capacityJ,hp.heatCapacityMJ*1e6);near(f.dryMol,hp.dryGasMolM2);near(f.p,d.localPressureMbar);near(f.p*(f.vapor/.01801528)/(f.dryMol+f.vapor/.01801528),d.vaporPartialMbar);
  near(liquidus(-f.t),f.salt/(f.salt+f.liquid),Number.isInteger(f.age)?1e-10:1e-3); // archive interpolation is not a new equilibrated daily step
 }
 const scenario=(frame,key)=>{
  const r=run(frame,CASES[key]);const {wet:a,trap:b,bed:c}=r.final,F=r.flux;
  const cond=q=>q.liquid+q.ice,water=cond(a)+cond(b)+a.v+b.v+c.ice+c.pore;
  const tag=a.taggedCond+a.taggedV+b.taggedCond+b.taggedV;
  near(water,24);near(a.salt+b.salt+c.s,.24);near(tag,frame.exposed);near(b.salt,0);
  near(c.ice+c.pore,frame.liquid-frame.exposed+frame.ice);
  const H=q=>(.01*.015*1e6+2400*(cond(q)+q.v)+850*q.salt)*q.tempC+334000*q.liquid+2834000*q.v;
  const Hc=c.C*c.T+334000*c.pore,delta=H(a)+H(b)+Hc-(frame.capacityJ*frame.t+334000*frame.liquid+2834000*frame.vapor),external=F.sunJ+F.skyJ-F.irJ;
  near(delta,external,1e-5);near((frame.capacityJ-(r.initial.wet.salt+r.initial.trap.salt)*850-2400*(frame.exposed+frame.vapor)-300),c.C);
  near((c.C*frame.t+334000*(frame.liquid-frame.exposed))-Hc,F.bedToWetJ+F.bedToTrapJ,1e-5);
  near((a.v+b.v+cond(a)+cond(b)),frame.vapor+frame.exposed);near((a.v+b.v),frame.vapor+F.evap+F.subl-F.dew-F.frost);
  const pvs=[a,b].map(q=>frame.p*q.v/(q.v+.01801528*frame.dryMol/2));
  assert.ok(pvs.every(x=>x>=0&&x<frame.p));
  for(const q of [a,b]){assert.ok(q.taggedCond<=cond(q)+1e-12&&q.taggedV<=q.v+1e-12);near(q.solidSalt+q.dissolvedSalt,q.salt);if(q.liquid>1e-9&&q.ice>1e-9&&q.solidSalt<1e-9)near(liquidus(-q.tempC),q.salt/(q.salt+q.liquid),1e-9);}
  const complete=r.nights.filter(n=>n.complete);assert.equal(complete.length,frame.age===70?3:4);for(const n of complete){assert.equal(n.survived,n.minLiquidKg>=1e-6);assert.equal(n.initialWaterSurvived,n.minTaggedLiquidKg>=1e-6);}
  assert.ok(r.nights.filter(n=>!n.complete).every(n=>n.survived===null));
  return {liquidNights:complete.filter(n=>n.survived).length,taggedNights:complete.filter(n=>n.initialWaterSurvived).length,minLiquidG:Math.min(...complete.map(n=>n.minLiquidKg))*1000,waterKg:water,saltKg:a.salt+b.salt+c.s,airInitialVaporKg:frame.vapor,airFinalVaporKg:a.v+b.v,externalJ:external,independentHeatResidualJ:delta-external,trapIceG:b.ice*1000,trapInitialSurfaceTagG:b.taggedCond*1000,trapInitialVaporG:(b.ice+b.liquid-b.taggedCond)*1000,wetLiquidG:a.liquid*1000,solidSaltG:a.solidSalt*1000};
 };
 // Check controls differing by one causal switch; use default geometric sizes in independent enthalpy bookkeeping.
 const x=Object.fromEntries(['baseline','sealed','coldSky','noBedLink'].map(k=>[k,scenario(FRAMES.firstFuture,k)]));
 assert.equal(x.baseline.liquidNights,3);assert.equal(x.baseline.taggedNights,3);assert.equal(x.coldSky.liquidNights,0);assert.equal(x.noBedLink.liquidNights,0);near(x.sealed.trapIceG,0);
 assert.ok(x.baseline.trapInitialSurfaceTagG/x.baseline.trapIceG<.001);assert.ok(x.baseline.trapInitialVaporG>3.87);
 const current=scenario(FRAMES.now,'baseline');near(current.wetLiquidG,0);near(current.trapInitialSurfaceTagG,0);assert.ok(current.trapIceG>2.9);
 report.brine={futureAge70:x,currentFrame:current,conclusion:'Conditional frost redistribution from existing vapor; night persistence not identified. No live change.'};
}
{
 const data=json(redox,'forcing.json');assert.equal(data.worldSHA256,worldSha);for(const [f,digest] of Object.entries(data.sourceSHA256))assert.equal(sha(rd(root,f)),digest);
 const {run,oneParcel}=await load(redox,'redox.mjs');
 const R=8.31446261815324,MW=.031998,waterMW=.018015,FeMW=.055845,faMW=.203771;
 // Use published elemental compositions and formation H/S rather than agent props(), inventory() or study().
 const dH=(-4*562.6-2*910.7+2*1478.2+2*285.8)*1000,dS=4*60.4+2*41.46-2*151-2*69.95-205.152;
 const dG=(T,aw,p)=>dH-T*dS-R*T*Math.log(p/100000*aw**2);
 const rows=data.rows;
 for(let age=0;age<rows.length;age++){
  const s=w.sample(w.epoch+age*DAY),h=s.hydrology.sites[i],x=h.diagnostics;
  const actual=[h.groundTempC+273.15,h.liquid,x.exposedLiquidKgM2,x.waterActivity,s.atmosphere.diagnostics.species.o2.moleFraction*x.localPressureMbar*100,x.localPressureMbar*100];
  for(let j=0;j<6;j++)if(actual[j]===null)assert.equal(rows[age][j],null);else near(actual[j],rows[age][j],1e-10);
 }
 assert.equal(rows.findIndex(x=>x[2]>=1e-6),70);
 const repeat=start=>{
  let mol=0,work=0,heat=0,k=0,end=null;
  for(let age=start;age<rows.length&&k<100;age++){
   const [T,,outside,aw,p]=rows[age];if(outside<1e-6||aw===null)continue;const n=p*.001/(R*T);
   // On these cases ΔG_eq threshold is fantastically below p; use full-depletion ideal gas integral.
   assert.ok(Math.exp((dH-T*dS)/(R*T)-2*Math.log(aw))*1e5<p*1e-20);
   mol+=n;work+=n*(-dG(T,aw,p)-R*T);heat+=n*(-dH-R*T);k++;end=age;
  }return {mol,work,heat,k,end};
 };
 const compare=start=>{
  const b=repeat(start),q=run(rows,{complete:true,startDay:start});
  near(q.usedVolumeL,b.k);near(q.consumedO2Mg,b.mol*MW*1e6,1e-10);near(q.suppliedO2Mg,b.mol*MW*1e6,1e-10);near(q.returnedO2Mg,0,1e-10);
  near(q.waterBoundMg,2*b.mol*waterMW*1e6,1e-5);near(q.feOxidizedMg,4*b.mol*FeMW*1e6);near(q.faConsumedMg,2*b.mol*faMW*1e6,1e-5);near(q.chemicalWorkCeilingJ,b.work,1e-10);near(q.heatIfNoWorkJ,b.heat,1e-10);
  // Reconstruct independent reactant/product atom balances for pure endmember phases.
  const n=b.mol,totals={Fe:4*n,Si:2*n,O:8*n+2*n+2*n,H:4*n},products={Fe:4*n,Si:2*n,O:2*4*n+2*2*n,H:4*n};for(const k of Object.keys(totals))near(totals[k],products[k]);
  return {first:q.firstReactionAge,last:q.lastReactionAge,molO2:b.mol,consumedO2Mg:q.consumedO2Mg,feOxidizedMg:q.feOxidizedMg,waterBoundMg:q.waterBoundMg,workJ:b.work,heatJ:b.heat,volumeL:b.k};
 };
 const early=compare(0),later=compare(365);assert.ok(early.workJ/later.workJ>20);
 // For each limited parcel, bound by independent reactants. No oxidant/donor/water -> zero.
 const p={T:265,aw:.93,p:1,volumeM3:.3,faMol:.02,accessibleWaterMol:.02,captureFraction:1};
 for(const q of [p,{...p,faMol:1e-8},{...p,accessibleWaterMol:2e-8},{...p,p:0},{...p,captureFraction:0}]){
  const a=oneParcel('goethite',q),cap=Math.min(q.p*q.volumeM3/(R*q.T)*q.captureFraction,q.faMol/2,q.accessibleWaterMol/2);near(a.dx,cap,1e-13);
 }
 report.redox={forcingSha:sha(rd(redox,'forcing.json')),verifiedFrames:rows.length,dH_JMol:dH,dS_JMolK:dS,firstDeltaG_JMol:dG(rows[70][0],rows[70][3],rows[70][4]),early,later,earlyLateWorkRatio:early.workJ/later.workJ,actualRate:null,gate:'Research only: distinct hypothetical parcel, no additional global oxygen loss.'};
}
{
 const r=json(radiation,'results.json'),b=json(radiation,'bins.json');
 assert.equal(r.strictWind.status,'blocked');assert.equal(r.clearedForLive,false);assert.equal(r.reportingOnly,true);
 assert.ok(Object.values(b.sols).every(x=>!(x.windMS??[]).some(Boolean)));
 const scores={};for(const [name,x] of [['fixed',r.fixed],...Object.entries(r.unqualifiedDiagnostic)]){
  const scoresSol=Object.fromEntries(Object.entries(x.held).map(([s,m])=>{const d=m.pairs.map(row=>row[2]-row[1]),rmse=Math.sqrt(d.reduce((z,e)=>z+e*e,0)/d.length),bias=d.reduce((z,e)=>z+e,0)/d.length;near(rmse,m.RMSE_K,2e-5);near(bias,m.biasK,2e-5);return [s,{rmse,bias,n:d.length}];}));
  const avg=Object.values(scoresSol).reduce((s,q)=>s+q.rmse,0)/Object.keys(scoresSol).length;near(avg,x.gates.meanRMSE_K,2e-5);assert.equal(x.gates.forcingGapPass,false);assert.equal(x.gates.RMSEPass,false);assert.equal(x.gates.biasPass,false);
  scores[name]={equalSolRMSE_K:avg,perSol:scoresSol};
 }
 assert.ok(Object.values(scores).every(x=>x.equalSolRMSE_K>r.persistenceMeanRMSE_K));
 report.radiation={strict:r.strictWind,lockedScores:scores,persistenceRMSE_K:r.persistenceMeanRMSE_K,postHocSpin185RMSE_K:r.edgeSensitivity.meanRMSE_K,earlyPhantomSunWm2:r.dataQC[184].approxSolarMidnightWm2,conclusion:'Missing qualified wind, >3h forcing gaps, all held-out estimates fail. NO-GO.'};
}
console.log(JSON.stringify(report,null,2));
