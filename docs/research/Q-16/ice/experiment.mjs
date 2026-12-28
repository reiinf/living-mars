import fs from 'node:fs';
import {SOL,materials,skin,veneer,experiment,L} from './season.mjs';
const q=JSON.parse(fs.readFileSync(new URL('./q15-cap.json',import.meta.url)));if(q.sourceSHA!=='3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0')throw Error('wrong Q15');
const volume={N:9.6e12,S:9.6e12/1.02},obs={N:3.5e15,S:6.6e15},scale={};
for(const side of ['N','S']){const p=q.entries[side],m=p.hemispherePeak.massKg;
 scale[side]={modelPeakKg:m,observePeakKg:obs[side],volumePeakM3:volume[side],modelMassVolumeRatio:m/volume[side],observedMassVolumeRatio:obs[side]/volume[side],
  polarBeltMassPeak:p.polarBeltPeak.massKgM2,polarBeltDepthAtDensities:[400,600,910,1560].map(rho=>({rho,depthM:p.polarBeltPeak.massKgM2/rho}))};
 if(side==='N'){let maxLocalCorrection=Math.max(0,p.polarBeltPeak.massKgM2-700)*p.polarBeltPeak.areaM2;scale.N.hypotheticalMaxLocalCorrectionKg=maxLocalCorrection;scale.N.fractionOfEntireHemisphereExcess=maxLocalCorrection/(m-obs[side]);}
}
const penetration=Object.entries(materials).map(([id,p])=>({id,properties:p,diurnalM:skin(p,SOL),annualM:skin(p,669*SOL),exampleFrostDepthM:id.startsWith('co2')?400/p.rho:null}));
const film=[];
for(const [id,h2oKg,area,k] of [['no',0,1,.02],['porous',.0917,1,.02],['denseConductive',.1834,1,3.4],['patch',.01,.01/.0917,.02]])for(const netBareW of [-10,15])film.push({id,netBareW,...veneer({h2oKg,area,k,solidFraction:id==='denseConductive'?1:.5,netBareW})});
const dt=SOL/16,nFrost=128;
const sensitivity=[];for(const n of [8,16,32,64,128])for(const frost of ['co2Compact','co2Porous']){const x=experiment({nFrost:n,frost},{dt});sensitivity.push({nFrost:n,frost,winterEndKg:x.winterEndKg,finalKg:x.finalKg,basalGasKg:x.basalGasKg,maxResidual:x.maxResidual});}
const cases={
 lumped:experiment({mode:'lumped'},{dt}),
 ventedCompact:experiment({nFrost,frost:'co2Compact'},{dt}),
 ventedPorousLowK:experiment({nFrost,frost:'co2Porous'},{dt}),
 lowGroundK:experiment({nFrost,frost:'co2Compact',ground:'regolith'},{dt}),
 noStoredWarmth:experiment({nFrost,frost:'co2Compact',groundK:148},{dt}),
 fullExistingFilm:experiment({nFrost,frost:'co2Compact'},{dt,film:{h2oKg:.0917,k:.02}}),
 patchExistingFilm:experiment({nFrost,frost:'co2Compact'},{dt,film:{h2oKg:.01,area:.01/.0917,k:.02}}),
 coarserControl:experiment({nFrost:8,frost:'co2Compact'},{dt:SOL/4})
};
const warmVsLowK=cases.lowGroundK.finalKg-cases.ventedCompact.finalKg,conditionalNorthAreaM2=596893e6,areaBound={areaM2:conditionalNorthAreaM2,warmVsLowKkgM2:warmVsLowK,extrapolatedConditionalMassKg:warmVsLowK*conditionalNorthAreaM2,fractionOfWholeNorthExcess:warmVsLowK*conditionalNorthAreaM2/(scale.N.modelPeakKg-scale.N.observePeakKg)};
const initialColdStorageBound=[2,5,10].map(deltaK=>({deltaK,sensibleJ:400*1000*deltaK,latentEquivalentCO2Kg:400*1000*deltaK/L}));
console.log(JSON.stringify({version:'Q16 finite local frost phase-conduction bracket',frozenQ15SourceSHA:q.sourceSHA,scale,penetration,film,initialColdStorageBound,sensitivity,areaBound,cases},null,2));
