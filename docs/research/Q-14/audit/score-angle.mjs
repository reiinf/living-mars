// New independent MY24/27 actual-geometry shortwave score. All model state frozen.
// Distinguish finite-band directional Lambert equivalent vs hemispheric proxy.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {gunzipSync} from 'node:zlib';import {execFileSync} from 'node:child_process';import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(fs.existsSync),sha=x=>createHash('sha256').update(x).digest('hex'),load=p=>import(pathToFileURL(p).href);
const opsPath=find([path.join(here,'../optics/optics.mjs'),path.join(here,'../mars-q14-optics/optics.mjs')]),root=find([process.env.MARS_ROOT,path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-method')].filter(x=>x&&fs.existsSync(path.join(x,'docs/research/Q-13/solar/solar.mjs'))));
const qswPath=path.join(root,'docs/research/Q-13/solar/solar.mjs'),surfPath=path.join(root,'docs/research/Q-13/solar/surface.mjs');
const O=await load(opsPath),{directionalSW}=await load(qswPath),{angularAlbedo}=await load(surfPath);
const input=JSON.parse(execFileSync('python3',[path.join(here,'join-dust.py')],{maxBuffer:20e6})),states=JSON.parse(gunzipSync(fs.readFileSync(path.join(here,'state-slice.json.gz'))));
if(states.tesRowsSHA!==input.tesSHA||states.dustRowsSHA!==input.sourceSHA)throw Error('state/input mismatch');
const mapPath=process.env.Q14_SURFACE??find([path.join(here,'../surface/coarse-derived.json.gz'),path.join(here,'../surface/coarse-derived.json'),path.join(here,'../mars-q14-surface/coarse-derived.json.gz'),path.join(here,'../mars-q14-surface/coarse-derived.json')]);let M=null,mapBytes=null;
if(mapPath){mapBytes=mapPath.endsWith('.gz')?gunzipSync(fs.readFileSync(mapPath)):fs.readFileSync(mapPath);const data=JSON.parse(mapBytes),m=new Map(data.maps.fig3Composite.bins.map(b=>[b.latMin+':'+b.lonMinEast,b]));M={lookup(lat,east){if(lat< -60||lat>=60)return null;const b=m.get(5*Math.floor(lat/5)+':'+30*Math.floor(((east%360+360)%360)/30));return b&&b.stats.main.coverage>=.7?b.stats.main.mean:null;}};}
const photons=10000, high=80000, phases={hg:O.hgPhase(.65),sideLower:O.sidePhase({width:24,upper:false}),sideUpper:O.sidePhase({width:24,upper:true})};
const known=input.rows.filter(z=>z.dustMap.known&&z.angularClosure),sum=v=>v.reduce((a,b)=>a+b,0),mean=v=>sum(v)/v.length;
const seedOf=z=>parseInt(sha(Buffer.from(z.v+':'+z.clock+':'+z.det)).slice(0,8),16);
const key=z=>z.v+':'+z.geoRow,latBand=z=>Math.max(0,Math.min(35,Math.floor((z.lat+90)/5))),lonCell=z=>Math.floor(z.lon/30);
function pre(z){
 const state=states.rows[key(z)];if(!state)throw Error('missing opening state');
 const {bareA45:bare,frostA:frost,openingCO2iceKgM2:m}=state,f=m/(1+m),A=bare*(1-f)+frost*f,
  layers=[0,1].map(()=>({tauVis:z.dustMap.tauVisApprox*.5,omega:.93,g:.65}));
 const swA=angularAlbedo({bareAlbedo:bare,frostAlbedo:frost,frostFraction:f})(z.mu);
 return {state,bare,frost,f,A,layers,swA,tau:z.dustMap.tauVisApprox,unc:z.dustMap.tauVisUNCApprox,seed:seedOf(z)};
}
function evaluate(z,{doHigh=false}={}){
 const x=pre(z),args={tau:x.tau,incidence:z.incidence,views:[{emission:z.emission,relativeAzimuth:z.relativeAzimuthDeg??0}],seed:x.seed,shape:[0,0],photons:doHigh?high:photons};
 const result={},closure={},save=(k,r)=>{if(!Number.isFinite(r.lambertEquivalent[0])||r.lambertEquivalent[0]<0)throw Error('bad optical output');
  result[k]=r.lambertEquivalent[0];closure[k]={R:r.reflect,S:r.surfaceAbsorbed,H:r.airAbsorbed,tail:r.truncated,residual:r.residual};};
 const old=directionalSW({S:1,mu:z.mu,albedo:x.A,layers:x.layers}),oldAngular=directionalSW({S:1,mu:z.mu,...x.swA,layers:x.layers});
 // Explicitly hemispheric proxies, NOT directional radiance.
 result.q13HemiSameA=old.reflected;result.q13HemiAngular=oldAngular.reflected;
 for(const [k,phase]of Object.entries(phases)){
  const cache=O.trace({...args,phase});save(k,O.evaluate(cache,x.A,.93));
  if(!doHigh){
   // Hypothesis sensitivity, not surface fit. Same photons and actual same-year τ.
   save(k+'BareLow',O.evaluate(cache,.9*x.bare*(1-x.f)+x.frost*x.f,.93));
   save(k+'BareHigh',O.evaluate(cache,1.1*x.bare*(1-x.f)+x.frost*x.f,.93));
   save(k+'NoFrostOptical',O.evaluate(cache,x.bare,.93));
   if(k==='hg'){save('hgSSALow',O.evaluate(cache,x.A,.90));save('hgSSAHigh',O.evaluate(cache,x.A,.96));}
   if(M){const A=M.lookup(z.lat,z.eastLon);if(A!=null){save(k+'Map',O.evaluate(cache,A*(1-x.f)+x.frost*x.f,.93));}}
  }
 }
 if(!doHigh)for(const [k,tau]of [['hgTauLow',Math.max(0,x.tau-x.unc)],['hgTauHigh',x.tau+x.unc]]){
  if(tau>5)continue;
  save(k,O.forward({...args,tau,phase:phases.hg,A:x.A,omega:.93}));
 }
 return {id:key(z),v:z.v,my:z.my,lat:z.lat,band:latBand(z),cell:lonCell(z),mu:z.mu,muView:z.muView,phase:z.phase,tau:x.tau,unc:x.unc,A:x.A,frostFraction:x.f,obs:z.A,
  // TES response curve integrated reference flux, not total SW.
  incProxy:Math.PI*.01666*1e4/z.rAU**2*z.mu,pred:result,closure};
}
function bins(rows,keys){
 const groups=new Map();
 for(const r of rows){const key=r.v+':'+r.band+':'+r.cell;if(!groups.has(key))groups.set(key,[]);groups.get(key).push(r);}
 const B=new Map();for(const rr of groups.values()){const q=rr[0],k=q.v+':'+q.band;if(!B.has(k))B.set(k,[]);
  B.get(k).push({v:q.v,band:q.band,obs:mean(rr.map(r=>r.obs)),inc:mean(rr.map(r=>r.incProxy)),obsRefl:mean(rr.map(r=>r.obs*r.incProxy)),pred:Object.fromEntries(keys.map(k=>[k,{A:mean(rr.map(r=>r.pred[k])),refl:mean(rr.map(r=>r.pred[k]*r.incProxy))}]))});
 }
 const out=[];
 for(const a of B.values()){if(a.length<6)continue;const q=a[0],b=q.band,area=(Math.sin((-85+b*5)*Math.PI/180)-Math.sin((-90+b*5)*Math.PI/180))/2;
  out.push({v:q.v,band:b,cells:a.length,area,inc:mean(a.map(r=>r.inc)),obs:mean(a.map(r=>r.obs)),obsRefl:mean(a.map(r=>r.obsRefl)),range:[Math.min(...a.map(r=>r.obs)),Math.max(...a.map(r=>r.obs))],pred:Object.fromEntries(keys.map(k=>[k,{A:mean(a.map(r=>r.pred[k].A)),refl:mean(a.map(r=>r.pred[k].refl))}]))});
 }
 return out;
}
function metric(B,k,weight){
 const w=B.map(weight),N=sum(w),m=f=>sum(B.map((r,j)=>w[j]*f(r)))/N;
 if(!N)return null;
 return {bands:B.length,bias:m(r=>r.pred[k].A-r.obs),rmse:Math.sqrt(m(r=>(r.pred[k].A-r.obs)**2)),obsMean:m(r=>r.obs),modelMean:m(r=>r.pred[k].A),
  withinCellRangePlus05:m(r=>r.pred[k].A>=r.range[0]-.05&&r.pred[k].A<=r.range[1]+.05?1:0),reflectedResponseProxyRMSE:Math.sqrt(m(r=>(r.pred[k].refl-r.obsRefl)**2))};
}
function scoring(rows,keys){
 const B=bins(rows,keys),result={rows:rows.length,bands:B.length,cases:{}};
 for(const k of keys)result.cases[k]={equal:metric(B,k,()=>1),area:metric(B,k,r=>r.area),solar:metric(B,k,r=>r.area*r.inc)};
 return result;
}
const results=known.map((z,j)=>{if(j%200===0)console.error('holdout',j,known.length);return evaluate(z);});
const keys=Object.keys(results[0].pred).filter(k=>!k.endsWith('Map')&&results.every(r=>Number.isFinite(r.pred[k]))),
 groups={all:scoring(results,keys),perProduct:Object.fromEntries(Object.keys(input.coverage).map(v=>[v,scoring(results.filter(r=>r.v===+v),keys)]))};
const mapped=results.filter(r=>Number.isFinite(r.pred.hgMap)&&Number.isFinite(r.pred.sideLowerMap)&&Number.isFinite(r.pred.sideUpperMap));
if(mapped.length){
 const mk=[...keys,'hgMap','sideLowerMap','sideUpperMap'];groups.mapCommon=scoring(mapped,mk);
 groups.mapCommonPerProduct=Object.fromEntries(Object.keys(input.coverage).map(v=>[v,scoring(mapped.filter(r=>r.v===+v),mk)]));
 const B=bins(mapped,mk),weighted=(f)=>sum(B.map(r=>r.area*r.inc*f(r)))/sum(B.map(r=>r.area*r.inc));
 groups.mapAttribution=Object.fromEntries(['sideLower','sideUpper'].map(k=>[k,{
 surfaceOnlyDeltaA:weighted(r=>r.pred.hgMap.A-r.pred.hg.A),
 phaseOnlyDeltaA:weighted(r=>r.pred[k].A-r.pred.hg.A),
 combinedDeltaA:weighted(r=>r.pred[k+'Map'].A-r.pred.hg.A),
 interactionDeltaA:weighted(r=>r.pred[k+'Map'].A-r.pred.hgMap.A-r.pred[k].A+r.pred.hg.A)
 }]));
}
const selected=[];
for(const v of Object.keys(input.coverage)){
 const x=known.filter(r=>r.v===+v).sort((a,b)=>seedOf(a)-seedOf(b)).slice(0,3);selected.push(...x);
}
const convergence=selected.map(z=>{const lo=results.find(r=>r.id===key(z)),hi=evaluate(z,{doHigh:true});return {id:key(z),tau:lo.tau,delta:Object.fromEntries(Object.keys(phases).map(k=>[k,hi.pred[k]-lo.pred[k]]))};});
const maxClosure=Object.fromEntries([...keys.filter(k=>!k.startsWith('q13')),...(mapped.length?['hgMap','sideLowerMap','sideUpperMap']:[])].map(k=>{const rr=results.filter(r=>r.closure[k]);return [k,{maxBudgetResidual:Math.max(...rr.map(r=>Math.abs(r.closure[k].residual))),maxTruncated:Math.max(...rr.map(r=>r.closure[k].tail)),minAbsorbed:Math.min(...rr.flatMap(r=>[r.closure[k].H,r.closure[k].S])),minReflected:Math.min(...rr.map(r=>r.closure[k].R))}];}));
const gates={};for(const k of Object.keys(phases)){const old=groups.all.cases.hg.equal,sel=groups.all.cases[k].equal,sol=groups.all.cases[k].solar;
 gates[k]={bias:Math.abs(sel.bias)<=.04,rmse:sel.rmse<=.08,improve:sel.rmse<=old.rmse-.01,noSeasonDegrade:Object.values(groups.perProduct).every(g=>g.cases[k].equal.rmse<=g.cases.hg.equal.rmse+.02),coverage:sol.withinCellRangePlus05>=.8,fullPhysicalGo:false};}
if(mapped.length){for(const k of ['hgMap','sideLowerMap','sideUpperMap']){const old=groups.mapCommon.cases.hg.equal,sel=groups.mapCommon.cases[k].equal,sol=groups.mapCommon.cases[k].solar;
gates[k]={sameMappedMask:true,bias:Math.abs(sel.bias)<=.04,rmse:sel.rmse<=.08,improve:sel.rmse<=old.rmse-.01,noSeasonDegrade:Object.values(groups.mapCommonPerProduct).every(g=>g.cases[k].equal.rmse<=g.cases.hg.equal.rmse+.02),coverage:sol.withinCellRangePlus05>=.8,fullPhysicalGo:false};
}}
console.log(JSON.stringify({reference:'new MY24/27 all holdout. Same local IR dust and frozen Q13 A45, fixed Lambertian A for all MC phase tests. q13Hemi* output is explicitly proxy, directional results are πI/Fnormal/μ0. No fit. τ uncertainty and bare ±10%/no frost are sensitivity, not selected values. Map is independently digitized Fig3 OMEGA MY26-30, not contemporaneous primary gridded archive or ideal vacuum Lambert: use as coarse sensitivity at coverage>=.7 and ±60 latitude only.',
 photons,high,source:{optics:sha(fs.readFileSync(opsPath)),q13SW:sha(fs.readFileSync(qswPath)),q13Surface:sha(fs.readFileSync(surfPath)),tes:input.tesSHA,dust:input.sourceSHA,state:sha(fs.readFileSync(path.join(here,'state-slice.json.gz'))),...(mapPath?{map:sha(mapBytes)}:{})},
 phaseDefinitions:Object.fromEntries(Object.entries(phases).map(([k,p])=>[k,{name:p.name,g:p.g,width:p.width??null}])),groups,gates,maxClosure,convergence,
 compactRows:results.map(({closure,...r})=>r)},null,2));
