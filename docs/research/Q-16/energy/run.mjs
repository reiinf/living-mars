import fs from 'node:fs';import zlib from 'node:zlib';import {createHash} from 'node:crypto';
import {DAY,YEAR,L,AREA,pureWaterIce,skin,absC,phaseC,periodicAdmittance,discreteAdmittance,fourier,replayFlux,q15Material,q15Grid,soilCells,periodicMoving,replayQ15Ground,lumpedFlux} from './thermal.mjs';
const read=f=>fs.readFileSync(new URL(f,import.meta.url)),hash=b=>createHash('sha256').update(b).digest('hex'),raw=zlib.gunzipSync(read('forcing.json.gz')),F=JSON.parse(raw),map=JSON.parse(read('map.json')),N=F.Ls.length;
const sum=a=>a.reduce((s,v)=>s+v,0),mean=a=>sum(a)/a.length,delta=(a,b)=>a.map((v,i)=>v-b[i]),maxAbs=a=>Math.max(...a.map(Math.abs)),rms=a=>Math.sqrt(mean(a.map(v=>v*v)));
const mix=(arr,w)=>arr.reduce((s,v,i)=>[s[0]+v[0]*w[i],s[1]+v[1]*w[i]],[0,0]);
function faceAdmittance(cells,lambda){
 const C=cells.map(x=>x.C),K=cells.slice(1).map((x,i)=>1/(cells[i].dz/(2*cells[i].k)+x.dz/(2*x.k))),y=discreteAdmittance(C,K,lambda),G=2*cells[0].k/cells[0].dz;
 const [a,b]=y,d=(G+a)**2+b*b;return [G*(a*(G+a)+b*b)/d,G*(b*(G+a)-a*b)/d];
}
function inspect(T,m,dm,incoming,q){
 const grow=dm.map((v,i)=>v>0&&m[i]>0),dark=grow.map((v,i)=>v&&incoming[i]<1e-8),p=m.indexOf(Math.max(...m)),minimum=m.indexOf(Math.min(...m));
 const season=Array.from({length:N},(_,i)=>((i-minimum+N)%N)<=((p-minimum+N)%N)&&m[i]>0);
 const calc=mask=>{const a=q.filter((_,i)=>mask[i]);return {days:a.length,meanWm2:a.length?mean(a):null,summedJm2:sum(a)*DAY,latentEquivalentKgM2:sum(a)*DAY/L};};
 return {annualMeanWm2:mean(q),growth:calc(grow),darkGrowth:calc(dark),minToPeak:calc(season),firstMinLs:F.Ls[minimum],peakLs:F.Ls[p],peakM:m[p],massCondensedKgM2:sum(dm.filter(x=>x>0))};
}
const results=[];
for(const b of F.bands){
 const {lo,lat,weight,rows,C,K}=b,north=lat>0,T=rows.map(x=>x[0]),m=rows.map(x=>x[1]),qActual=rows.map(x=>x[2]),incoming=rows.map(x=>x[3]),dm=rows.map(x=>x[4]),coeff=fourier(T),base=q15Material(north),src=map.bands.find(x=>x.lo===lo),grid=q15Grid(north);
 if(maxAbs(delta(C,grid.C))>1e-8||maxAbs(delta(K,grid.K))>1e-12)throw Error('frozen Q15 ground differs');
 const exact=replayQ15Ground(C,K,b.initialGroundK,T),exactReplay={maxFluxErrorWm2:maxAbs(delta(exact.q,qActual)),maxClosingErrorK:maxAbs(delta(exact.closing,b.finalGroundK)),annualOpeningClosingGroundJm2:sum(C.map((c,j)=>c*(b.finalGroundK[j]-b.initialGroundK[j]))),annualFromLedgerJm2:sum(qActual)*DAY};
 const q15=replayFlux(coeff,N,l=>discreteAdmittance(C,K,l)),qFine=replayFlux(coeff,N,l=>periodicAdmittance(base,l)),meshEffect=delta(qFine,q15);
 const areaFrac=src?.supportFraction??0,bins=src?.bins??[];
 if(Math.abs(sum(bins.map(x=>x.areaFraction))-areaFrac)>1e-10)throw Error('area closure');
 function mapped(ice){return replayFlux(coeff,N,l=>mix([periodicAdmittance(base,l),...bins.map(z=>periodicAdmittance({k:z.upperInertia**2/base.cv,cv:base.cv,depth:z.depthM,below:ice},l))],[1-areaFrac,...bins.map(z=>z.areaFraction)]));}
 const mapSame=delta(mapped(base.below),qFine),mapPure=delta(mapped(pureWaterIce),qFine);
 const solid=soilCells(base),qCell=replayFlux(coeff,N,l=>faceAdmittance(solid,l)),lump735=lumpedFlux(T,m,qCell,735),lump1000=lumpedFlux(T,m,qCell,1000);
 // Fixed conditional mass/temperature, opaque cap with no basal illumination.
 // Set cp1000 for both material controls and zero-R bound, separate cp correction.
 const dense=periodicMoving(T,m,solid,{rho:1606,k:.63,cp:1000,nf:8}),porous=periodicMoving(T,m,solid,{rho:500,k:.63*500/1606,cp:1000,nf:8});
 const r={lo,hi:b.hi,lat,areaWeight:weight,coverage:areaFrac,exactReplay,periodicSpinOffset:inspect(T,m,dm,incoming,delta(q15,qActual)),actual:inspect(T,m,dm,incoming,qActual),periodicBaselineError:{rmseWm2:rms(delta(q15,qActual)),maxWm2:maxAbs(delta(q15,qActual)),annualMeanWm2:mean(delta(q15,qActual))},numericalMeshOnly:inspect(T,m,dm,incoming,meshEffect),jointMapSameLowerProperties:inspect(T,m,dm,incoming,mapSame),jointMapPureWaterIce:inspect(T,m,dm,incoming,mapPure),frostCpChange:inspect(T,m,dm,incoming,delta(lump1000,lump735)),denseFrostResistance:inspect(T,m,dm,incoming,delta(dense.q,lump1000)),porousFrostResistance:inspect(T,m,dm,incoming,delta(porous.q,lump1000)),
  frostLedger:{dense:{maxResidualJm2:dense.maxResidual,maxRemapResidualJm2:dense.maxRemapResidual,periodicClosureK:dense.maxPeriodK,yearDriftWm2:dense.maxYearFluxChange,maxBaseDeltaK:dense.maxBaseDeltaK,annualBoundaryJm2:dense.qNet,annualMassSensibleJm2:dense.massSensible,annualStorageJm2:dense.dE},porous:{maxResidualJm2:porous.maxResidual,maxRemapResidualJm2:porous.maxRemapResidual,periodicClosureK:porous.maxPeriodK,yearDriftWm2:porous.maxYearFluxChange,maxBaseDeltaK:porous.maxBaseDeltaK,annualBoundaryJm2:porous.qNet,annualMassSensibleJm2:porous.massSensible,annualStorageJm2:porous.dE}},
  peakThickness:{denseM:Math.max(...m)/1606,porousM:Math.max(...m)/500}};
 if(lat===-57.5||lat===-77.5){const finer=soilCells(base,{refine:2}),qb=replayFlux(coeff,N,l=>faceAdmittance(finer,l)),v=periodicMoving(T,m,finer,{rho:500,k:.63*500/1606,cp:1000,nf:16}),fineEffect=inspect(T,m,dm,incoming,delta(v.q,lumpedFlux(T,m,qb,1000)));
 r.refinement={fineFrostCells:16,fineGroundCells:finer.length,coarseGroundCells:solid.length,coarseGrowthKgM2:r.porousFrostResistance.growth.latentEquivalentKgM2,fineGrowthKgM2:fineEffect.growth.latentEquivalentKgM2,deltaGrowthKgM2:fineEffect.growth.latentEquivalentKgM2-r.porousFrostResistance.growth.latentEquivalentKgM2,maxResidualJm2:v.maxResidual,periodicClosureK:v.maxPeriodK};}
 results.push(r);
}
const groups=[['S50–60',r=>r.lat< -50&&r.lat>=-60],['S60–70',r=>r.lat< -60&&r.lat>=-70],['S70–80',r=>r.lat< -70&&r.lat>=-80],['S80–90',r=>r.lat<=-80],['S50–90',r=>r.lat<0],['N50–90',r=>r.lat>0]];
const keys=['periodicSpinOffset','numericalMeshOnly','jointMapSameLowerProperties','jointMapPureWaterIce','frostCpChange','denseFrostResistance','porousFrostResistance'];
const regional=groups.map(([group,match])=>{const R=results.filter(match),w=sum(R.map(r=>r.areaWeight));return {group,areaM2:w*AREA,coverage:sum(R.map(r=>r.areaWeight*r.coverage))/w,annualActualGroundWm2:sum(R.map(r=>r.actual.annualMeanWm2*r.areaWeight))/w,actualGrowthCondensedE15kg:sum(R.map(r=>r.actual.massCondensedKgM2*r.areaWeight))*AREA/1e15,delta:Object.fromEntries(keys.map(k=>[k,Object.fromEntries(['growth','darkGrowth','minToPeak'].map(v=>[v,sum(R.map(r=>r[k][v].latentEquivalentKgM2*r.areaWeight))*AREA/1e15]))]))};});
const harmonic=results.filter(r=>Math.abs(r.lat)===77.5).map(r=>{const b=q15Material(r.lat>0),g=q15Grid(r.lat>0),w=2*Math.PI/N,l=[(1-Math.cos(w))/DAY,Math.sin(w)/DAY],x=periodicAdmittance(b,l),y=discreteAdmittance(g.C,g.K,l),p=periodicAdmittance({...b,below:pureWaterIce},l);return {lat:r.lat,annualSkin:{upper:skin(b.k,b.cv,YEAR),deep:skin(b.below.k,b.below.cv,YEAR),pureIce:skin(pureWaterIce.k,pureWaterIce.cv,YEAR)},exactSameGround:{magnitude:absC(x),phaseDeg:phaseC(x)},q15Discrete:{magnitude:absC(y),phaseDeg:phaseC(y)},pureIceSameBurial:{magnitude:absC(p),phaseDeg:phaseC(p)}};});
const pho=map.phoenix,obsI=Math.sqrt(pho.independentTECPk*pho.independentTECPcv);
console.log(JSON.stringify({source:{forcingRaw:hash(raw),map:hash(read('map.json')),operator:hash(read('thermal.mjs')),q15Series:F.sourceSeriesSHA,q15Ledger:F.ledgerRawSHA},
 criteria:'no active integration; independent Phoenix material properties and MCS/THEMIS-derived mapping vs frozen Q15; exact finite thermal conservation and periodic spin; mass-equivalent diagnostic at fixed boundary m and T, not predicted cap change. Compare direction and magnitude per region, uncertainty and coverage.',
 harmonic,phoenix:{...pho,independentTECPInertia:obsI,mapDepthErrorM:pho.nearestDepthM-pho.independentInSituDepthMeanM,mapTIRelativeError:pho.nearestTI/obsI-1},
 stepBound:{description:'Homogeneous semi-infinite ideal step 40K, 180 Earth days, not actual polar heat. No ice cover or gradients from earlier seasons. E release=2 I ΔT sqrt(t/π).',deltaHeatJm2:2*(Math.sqrt(pureWaterIce.k*pureWaterIce.cv)-800)*40*Math.sqrt(180*DAY/Math.PI),deltaCO2kgM2:2*(Math.sqrt(pureWaterIce.k*pureWaterIce.cv)-800)*40*Math.sqrt(180*DAY/Math.PI)/L},
 results,regional},null,2));
