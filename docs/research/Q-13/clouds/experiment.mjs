import {writeFileSync} from 'node:fs';import {H2O,MCS,massTau,h2oCompare,mcsNadir,planckFrac} from './optics.mjs';
const water=[];const modes=['spectral','gray','spectralAbsOnly','grayAbsOnly'];
for(const tauVis of [.1,.5,1]){
 const m=massTau('h2o',4e-6,tauVis,2.5);
 for(const b of [
   {id:'night-low',Ts:180,Tlayers:[190],SW:0,downLW:20},{id:'night-high',Ts:180,Tlayers:[165],SW:0,downLW:20},
   {id:'night-no-background',Ts:180,Tlayers:[180],SW:0,downLW:0},
   {id:'day',Ts:245,Tlayers:[180],SW:400,downLW:10}
 ]){
  const {id,...x}=b;const rec={id,tauVis,m,inventoryKg:.01,remainingKg:.01-m,delta:{}};for(const mode of modes){const q=h2oCompare({...x,cloudKgByLayer:[m],inventoryKg:.01,mode});
  rec.delta[mode]={...q.delta,energyClosure:q.cloud.closure,perBandDeltaGround:q.cloud.IR.map((v,i)=>v.ground-q.clear.IR[i].ground)};}
  water.push(rec);
 }
 // Same total condensed column, distinct layer, identical gas boundary.
 const x={Ts:180,Tlayers:[190,165],SW:0,downLW:8,gasAbsByBand:[[0,0],[.2,.1],[.6,.6],[.1,.05],[0,0]]};
 // This background is only an overlap/placement sensitivity, not a gas retrieval.
 for(const patch of [[m,0],[0,m],[m*.5,m*.5]]){
 const q=h2oCompare({...x,cloudKgByLayer:patch,inventoryKg:.01,mode:'spectral'});
 water.push({id:'layer-overlap',tauVis,m,inventoryKg:.01,remainingKg:.01-m,patch,delta:{spectral:q.delta},energyClosure:q.cloud.closure});
 }
}
const polar=[];
for(const tauVis of [.04,.19,.34,1])for(const Tc of [128,138,145])for(const eps of [.85,1]){
 const m=massTau('co2',46e-6,tauVis,2.55),A4=mcsNadir({channel:'A4',massKgM2:m,Ts:144,Tc,eps}),A5=mcsNadir({channel:'A5',massKgM2:m,Ts:144,Tc,eps});
 polar.push({tauVis,m,Ts:144,Tc,eps,A4,A5,clearContrastK:A4.TbClear-A5.TbClear,proxyContrastK:A4.TbFirst-A5.TbFirst,
  cloudDeltaContrastK:(A4.TbFirst-A5.TbFirst)-(A4.TbClear-A5.TbClear),
  rigorousNoHotterSourceContrastBounds:[A4.TbDirect-A5.TbMax,A4.TbMax-A5.TbDirect]});
}
const planckTails=[140,180,210,245,273].map(T=>({T,lt5:planckFrac(T,0,5),gt100:planckFrac(T,100,Infinity)}));
// Independent older single-orbit retrieval; NOT raw radiance holdout and not an identical detector response.
const observation={A4:[.19,.03],A5:[.19,.05],B1:[.14,.05],B2:[.14,.04]};
const individual=Object.entries(observation).map(([k,[v,e]])=>({channel:k,observedTau:v,range:e,
 modelAtVisible019:.19*MCS[k].Q/2.55,compatibleVisibleTau:[(v-e)*2.55/MCS[k].Q,(v+e)*2.55/MCS[k].Q]}));
const mcsCrossCheck={source:'Hayne et al 2012 Table2 Sep25 2006, 50µm retrieval, compare Stevens2025 46µm MCS Qext; channel-response differences and retrieval uncertainties',individual,
 simultaneousInterval:[Math.max(...individual.map(v=>v.compatibleVisibleTau[0])),Math.min(...individual.map(v=>v.compatibleVisibleTau[1]))]};
const result={schema:'q13-cloud-spectral-v1',basis:{H2O,MCS,notes:'Measured/model-informed fixed optical coefficients. H2O 4µm, CO2 46µm; fixed existing condensate, not generated from nothing. Outside HW bands transparent (missing tails). CO2 MCS narrow channels only; no broadband climate extrapolation.'},water,polar,planckTails,mcsCrossCheck};
const out=JSON.stringify(result,null,2)+'\n';if(process.argv.includes('--write'))writeFileSync(new URL('results.json',import.meta.url),out);else process.stdout.write(out);
