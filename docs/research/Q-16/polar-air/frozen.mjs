import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
import {A,CP,G,DAY,L,SIG,ncMolarMass,xFromMass,darkBand,allocate,flux,neutralH,tfPa} from './frost-bound.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),root=[process.env.MARS_Q16_ROOT,path.resolve(here,'../mars-live-q15'),path.resolve(here,'../../../..')].filter(Boolean).find(p=>fs.existsSync(path.join(p,'docs/research/Q-15/carbon/solver.mjs')));
if(!root)throw Error('Q15 repo missing');
const importFile=x=>import(pathToFileURL(path.join(root,x)).href);
const Q11=await importFile('docs/research/Q-11/carbon/twolayer.mjs'),prior=await importFile('docs/research/Q-11/carbon/run.mjs');
const H=b=>createHash('sha256').update(b).digest('hex'),get=(f)=>JSON.parse(fs.readFileSync(f));
const bands=Q11.mesh(prior.mola,36),nc={...prior.canonicalQ};delete nc.co2;const ncMbar=Object.values(nc).reduce((a,b)=>a+b,0),mNC=ncMolarMass(nc);
const SHA='3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0';
const extract=process.argv.includes('--extract');
if(extract){
 const file=process.env.Q15_CSV??path.join(here,'../mars-q15-carbon/verticalSW.csv');
 const raw=fs.readFileSync(file);if(H(raw)!==SHA)throw Error('not exact Q15 paired CSV');
 const rows=raw.toString().trim().split(/\r?\n/).slice(1).map(l=>{
  const z=l.split(',').map(Number);
  return [z[0],z[1],z[2],...bands.flatMap((b,i)=>Math.abs(b.lat)>=62.5?z.slice(3+i*4,7+i*4):[])];
 });
 fs.writeFileSync(1,JSON.stringify({sourceSHA256:SHA,columns:['model_day','midstep_Ls_deg','PdryMbar',...bands.flatMap((b,i)=>Math.abs(b.lat)>=62.5?['groundK','lowerK','upperK','iceKgM2'].map(k=>k+'_'+b.lat):[])],rows})+'\n');process.exit(0);
}
const data=JSON.parse(gunzipSync(fs.readFileSync(path.join(here,'model-polar.json.gz'))));
if(data.sourceSHA256!==SHA||data.rows.length!==687)throw Error('invalid frozen series fixture');
const provided=data.rows.map(r=>{let j=3;return{day:r[0],ls:r[1],PdryMbar:r[2],arr:bands.map(b=>Math.abs(b.lat)>=62.5?{Tg:r[j++],Ta:r[j++],upper:r[j++],ice:r[j++]}:null)};});
const mean=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null,median=a=>a.length?(a=[...a].sort((a,b)=>a-b),(a[Math.floor((a.length-1)/2)]+a[Math.floor(a.length/2)])/2):null,range=a=>a.length?[Math.min(...a),Math.max(...a)]:null,stats=a=>({n:a.length,mean:mean(a),median:median(a),range:range(a),RMSE:a.length?Math.sqrt(mean(a.map(x=>x*x))):null});
const arc=(a,b)=>Math.abs((a-b+540)%360-180);
const observations=get(path.join(here,'ro-profiles.json')).profiles;
function obsScore(hemi){
 const match=observations.filter(r=>r.lat*hemi>0).map(o=>{
  const m=provided.reduce((a,b)=>arc(a.ls,o.ls)<arc(b.ls,o.ls)?a:b),i=Math.max(0,Math.min(35,Math.floor((o.lat+90)/5))),q=m.arr[i];
  if(!q)throw Error('missing polar column');
  const tf=o.frostPointConditionalK;
  return {id:o.id,ls:o.ls,lat:o.lat,MY:o.MY,nearSupported:o.nearSupported,lowPointM:o.pointLow.zAboveRefSurfaceM,
    obsNearCoverage:o.layers.near.coverage,lowestDeltaNominalK:o.pointLow.T_K-tf.nominal957,lowestDeltaEF6K:o.pointLow.T_K-tf.EF6,lowestDeltaEF8K:o.pointLow.T_K-tf.EF8,
    modelLs:m.ls,modelGroundK:q.Tg,modelLowerK:q.Ta,modelIceKgM2:q.ice,modelGradientK:q.Ta-q.Tg,
    lowerCovered:o.layers.lower.coverage,lowerObservedK:o.layers.lower.meanK,lowerErrorK:q.Ta-o.layers.lower.meanK,
    lowerMinusBottomObservedK:o.layers.lower.meanK-o.pointLow.T_K};
 });
 const l=match.filter(r=>r.lowerCovered>=.8);
 return {n:match.length,nearSupported:match.filter(r=>r.nearSupported).length,lowPointM:stats(match.map(r=>r.lowPointM)),nearPressureCoverage:stats(match.map(r=>r.obsNearCoverage)),bottomMinusConditionalNominalFrostK:stats(match.map(r=>r.lowestDeltaNominalK)),bottomMinusEF6FrostK:stats(match.map(r=>r.lowestDeltaEF6K)),bottomMinusEF8FrostK:stats(match.map(r=>r.lowestDeltaEF8K)),lowerSupported:l.length,lowerErrorK:stats(l.map(r=>r.lowerErrorK)),lowerMinusBottomObservedK:stats(l.map(r=>r.lowerMinusBottomObservedK)),modelLowerMinusGroundK:stats(l.map(r=>r.modelGradientK)),rows:match};
}
const scenarios={control:{northEF:0,northKm:0,southEF:0},moderateEnvelope:{northEF:6,northKm:.8,southEF:6},strongEnvelope:{northEF:8,northKm:2,southEF:7}};
function fresh(){return{n:0,areaDays:0,baselineHground:0,baseHscale:0,offHdelta:0,halfHdelta:0,doubleHdelta:0,Hneg:0,Hpos:0,Hnet:0,neutralH5:0,neutralH10Rough:0,IRsaved:0,sensibleHeatingDelta:0,blackbodyMax:0,combined:0,tfDropK:[],tfDropWeighted:0,maxOpeningFloorMismatchK:0,energyLedgerResidual:0,maxJamesOffsetK:0};}
const out={};
for(const [name,scenario] of Object.entries(scenarios)){
 const hem={north:fresh(),south:fresh()};let bad=0,resid=0,bg=[],maxTarget=0,maxBaseNC=0;
 for(const d of provided){
  const ice=d.arr.map(x=>x?.ice??0);
  const a=allocate({PdryMbar:d.PdryMbar,ncMbar,mNC,bands,ls:d.ls,ice,scenario});
  if(!a.known){bad++;continue;}resid=Math.max(resid,Math.abs(a.residualMbar));bg.push(a.backgroundX);maxTarget=Math.max(maxTarget,a.targetMassFraction);maxBaseNC=Math.max(maxBaseNC,ncMbar/d.PdryMbar);
  for(let i=0;i<36;i++){
   const b=bands[i],q=d.arr[i];if(!q||!darkBand(b,d.ls)||!(q.ice>1e-6))continue;
   const h=hem[b.lat>0?'north':'south'],z=a.rows[i],w=b.w,p=z.pLocalPa,baseH=.09*p/636;
   const F=flux(baseH,q.Tg,q.Ta),Fhalf=flux(baseH*.5,q.Tg,q.Ta),F2=flux(baseH*2,q.Tg,q.Ta);
   const calm=neutralH({pPa:p,T:q.Ta,xNC:z.surfaceX,mNC,U:5,z0:.01});const rough=neutralH({pPa:p,T:q.Ta,xNC:z.surfaceX,mNC,U:10,z0:.1});
   const t0=Q11.tf(z.pCO2BaselinePa/100),t1=Q11.tf(z.pCO2Pa/100),drop=t0-t1,emissivity=(q.ice/(q.ice+1))*(b.lat>0?.84:.87)+.96/(q.ice+1);
   // Counterfactual evaluating only at frost floor; frozen state remains
   // unmodified and same atmospheric downwelling (not spectral recompute).
   const bb=SIG*(t0**4-t1**4),ir=emissivity*bb,deltaH=flux(baseH,t1,q.Ta).surface-flux(baseH,t0,q.Ta).surface;
   h.n++;h.areaDays+=w;h.baselineHground+=F.surface*w;h.baseHscale+=baseH*w;h.offHdelta+=-F.surface*w;h.halfHdelta+=(Fhalf.surface-F.surface)*w;h.doubleHdelta+=(F2.surface-F.surface)*w;
   h.Hneg+=Math.min(0,F.surface)*w;h.Hpos+=Math.max(0,F.surface)*w;h.Hnet+=F.surface*w;h.neutralH5+=calm*w;h.neutralH10Rough+=rough*w;
   h.IRsaved+=ir*w;h.sensibleHeatingDelta+=deltaH*w;h.blackbodyMax+=bb*w;h.combined+=(ir+deltaH)*w;h.tfDropK.push(drop);h.tfDropWeighted+=w*drop;h.maxOpeningFloorMismatchK=Math.max(h.maxOpeningFloorMismatchK,Math.abs(q.Tg-t0));
   h.energyLedgerResidual=Math.max(h.energyLedgerResidual,Math.abs(F.surface+F.air),Math.abs(deltaH+(flux(baseH,t1,q.Ta).air-flux(baseH,t0,q.Ta).air)));
   h.maxJamesOffsetK=Math.max(h.maxJamesOffsetK,Math.abs(tfPa(z.pCO2Pa)-t1));
  }
 }
 const results=Object.fromEntries(Object.entries(hem).map(([k,h])=>{
  const v=h.areaDays,convert=A*DAY/L/1e15,fields=['baselineHground','offHdelta','halfHdelta','doubleHdelta','Hneg','Hpos','Hnet','IRsaved','sensibleHeatingDelta','blackbodyMax','combined'];
  return[k,{nBandDays:h.n,areaDaysGlobalFraction:v,meanAreaFractionPerDay:v/687,means_Wm2:Object.fromEntries(fields.map(k=>[k,h[k]/v])),conditionalConductances_Wm2K:Object.fromEntries(['baseHscale','neutralH5','neutralH10Rough'].map(k=>[k,h[k]/v])),energyEquivalentE15kg:Object.fromEntries(fields.map(k=>[k,h[k]*convert])),frostDepressionK:{...stats(h.tfDropK),areaWeightedMean:h.tfDropWeighted/v},maxFrozenSurfaceFloorMismatchK:h.maxOpeningFloorMismatchK,maxFrostLawDifferenceK:h.maxJamesOffsetK,energyLedgerResidual:h.energyLedgerResidual}];
 }));
 out[name]={scenario,failedDays:bad,maxNCAndCO2MassErrorMbar:resid,backgroundMoleFraction:range(bg),maxTargetNCGlobalMassFraction:maxTarget,maxAvailableGlobalNCMassFraction:maxBaseNC,hemisphere:results};
}
console.log(JSON.stringify({scope:'Frozen Q15 paired last year. Full-day dark complete bands with existing frost. Sensitivity envelopes, no dynamically moved mass, no atmospheric heating. Real surface depletion ranges, not seasonally resolved source map.',sourceSHA256:SHA,fixtureSHA256:H(fs.readFileSync(path.join(here,'model-polar.json.gz'))),NC:{globalSpeciesMbar:nc,ncMbar,mNC},observations:{north:obsScore(1),south:obsScore(-1)},scenarios:out},null,2));
