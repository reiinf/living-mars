// Independent prior and new TES angle-matched observed Lambert proxy; no tuning.
// This compares modeled hemispheric R/S, not a directional sensor radiance model.
import fs from 'node:fs';import path from 'node:path';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {fileURLToPath,pathToFileURL} from 'node:url';import {gunzipSync} from 'node:zlib';import {execFileSync} from 'node:child_process';
import {bareSurface,dataSHA} from './map.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),root=process.env.MARS_ROOT??[path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-method')].find(x=>fs.existsSync(path.join(x,'docs/research/Q-13/solar/solar.mjs'))),audit=process.env.Q14_AUDIT??[path.resolve(here,'../audit'),path.resolve(here,'../mars-q14-audit')].find(x=>fs.existsSync(path.join(x,'join-dust.py')));
const hash=b=>crypto.createHash('sha256').update(b).digest('hex'),PIN={
 'docs/research/Q-13/solar/solar.mjs':'6da643d961f5783775808f15bc54667fbca55f9cb4b23e707bf4108ce8b5c641',
 'docs/research/Q-13/solar/surface.mjs':'61e101c0b8a08533e03ba7706ca090fa14c32268062970654ffa89f7d903c567',
 'docs/research/Q-13/audit/tes-sw-rows.tar.gz':'6e88aadadc58d59ff0cdbbe01828d97cefdf0f24fcf6b26f4d5b769ff2fd8ee8',
 'docs/research/Q-13/audit/tes-sw.py':'f4f265071f989f77840b13726e90f88afa9d1e5579113653c847401bed7b6ee7',
 'docs/research/Q-12/dust/observed-dust.json':'d45902d5f8391978fcd8b31c2951d3a258e92ef17ef987e2e6379883e72ad70e',
 'docs/research/Q-13/carbon/directional.json.gz':'90a3d32bcc1019edcebc765cbf08222cb72847bd3a1329c5cf8ec5e5382b1d70'};
const NEWPIN={'tes-new.py':'3d953bb50493a3feeeb07c85b34de77ebc7544fa77888d291e8812a7b0ab8e4e','join-dust.py':'12223bf31702aa1f1fe32fba5ce949e9444e33b42d62919208cc2288c045b98e','tes-new-rows.tar.gz':'25d84abb6024740c9f197d067c510684e412641ecc16bf56e47bf2bc5885e27d','dust-new-maps.tar.gz':'0ef44fd346da5ad0ab65f1d371b2296ae628e87cf55780cf4dbd4149b2adb539'};
const INPUT_FROST_SHA='b496d7dbda785fcb5574ba7cf782ca3752f73899942d4865880a305f9e36d438';
const mean=a=>a.reduce((z,v)=>z+v,0)/a.length,sum=a=>a.reduce((a,b)=>a+b,0),delta=(x,y)=>Math.abs((x-y+540)%360-180),lonWrap=x=>((x%360)+360)%360;
function priorDust(maps,ls,i){
 const dup=[...maps.map(m=>({...m,ls:m.ls-360})),...maps,...maps.map(m=>({...m,ls:m.ls+360}))];const j=dup.findIndex(m=>m.ls>=ls),a=dup[j-1],b=dup[j];
 const va=a.bands[i].usableMeanTauVisLocal,vb=b.bands[i].usableMeanTauVisLocal;let val=null;
 if(va!==null&&vb!==null&&b.ls-a.ls<=30)val=va+(vb-va)*(ls-a.ls)/(b.ls-a.ls);else if(va!==null&&ls-a.ls<=10)val=va;else if(vb!==null&&b.ls-ls<=10)val=vb;
 return val; // no fallback in primary score
}
const cases=['baseline25','baseline25Angular','q13NominalAngular','mappedZonal','mappedLocal','mappedLocalAngular','mappedLocalLow','mappedLocalHigh'];
function summarize(rows){
 const byCell=new Map();for(const z of rows){const key=[z.v,z.i,z.j].join(':');if(!byCell.has(key))byCell.set(key,[]);byCell.get(key).push(z)}
 const byBand=new Map();for(const z of byCell.values()){
  const key=z[0].v+':'+z[0].i,c={n:z.length,obs:mean(z.map(a=>a.obs)),I:mean(z.map(a=>a.I)),reflObs:mean(z.map(a=>a.obs*a.I)),p:Object.fromEntries(cases.map(k=>[k,{A:mean(z.map(a=>a.p[k])),refl:mean(z.map(a=>a.p[k]*a.I))}]))};
  if(!byBand.has(key))byBand.set(key,[]);byBand.get(key).push(c);
 }
 const bands=[...byBand].filter(([k,a])=>a.length>=6).map(([k,a])=>{
  const [v,i]=k.split(':'),w=Math.sin((5*+i-85)*Math.PI/180)-Math.sin((5*+i-90)*Math.PI/180);
  return {v,i:+i,w,cells:a.length,n:sum(a.map(c=>c.n)),obs:mean(a.map(c=>c.obs)),I:mean(a.map(c=>c.I)),lo:Math.min(...a.map(c=>c.obs)),hi:Math.max(...a.map(c=>c.obs)),reflObs:mean(a.map(c=>c.reflObs)),p:Object.fromEntries(cases.map(k=>[k,{A:mean(a.map(c=>c.p[k].A)),refl:mean(a.map(c=>c.p[k].refl))}]))};});
 const out={selectedRows:rows.length,eligibleRows:sum(bands.map(b=>b.n)),eligibleCells:sum(bands.map(b=>b.cells)),bands:bands.length,method:'Equal occupied longitude cells within each >=6/12 cells latitude stripe; equal bands, area weights, solar weighted; compare near-nadir Lambert proxy not true hemispheric.',scores:{}};
 if(!bands.length)return out;
 for(const c of cases){const e=bands.map(b=>b.p[c].A-b.obs),f=bands.map(b=>b.p[c].refl-b.reflObs),ok=bands.map(b=>+(b.p[c].A>=b.lo-.05&&b.p[c].A<=b.hi+.05));
  const weighted=(v,w)=>sum(v.map((x,j)=>x*w[j]))/sum(w),weights=bands.map(b=>b.I*b.w),area=bands.map(b=>b.w);
  out.scores[c]={bias:mean(e),rmse:Math.sqrt(mean(e.map(v=>v*v))),areaWeightedBias:weighted(e,area),solarAreaWeightedBias:weighted(e,weights),solarAreaWeightedRMSE:Math.sqrt(weighted(e.map(v=>v*v),weights)),responseWeightedReflectedProxyRMSE:Math.sqrt(mean(f.map(v=>v*v))),countRangePlus05:mean(ok),solarAreaWeightedRangePlus05:weighted(ok,weights)};
 }return out;
}
export async function compare(){
 if(!root||!audit)throw Error('MARS_ROOT and Q14_AUDIT needed');for(const [n,h] of Object.entries(PIN))assert.equal(hash(fs.readFileSync(path.join(root,n))),h,n);
 for(const [n,h] of Object.entries(NEWPIN))assert.equal(hash(fs.readFileSync(path.join(audit,n))),h,n);
 const q13=await import(pathToFileURL(path.join(root,'docs/research/Q-13/solar/solar.mjs')).href),surf=await import(pathToFileURL(path.join(root,'docs/research/Q-13/solar/surface.mjs')).href);
 const f=fs.readFileSync(path.join(here,'frozen-frost.json.gz'));assert.equal(hash(f),INPUT_FROST_SHA);const frost=JSON.parse(gunzipSync(f));const q13manifest=JSON.parse(gunzipSync(fs.readFileSync(path.join(root,'docs/research/Q-13/carbon/directional.json.gz'))));assert.equal(frost.sourceSeriesSHA256,q13manifest.rows.directional.seriesSHA256);
 const old=JSON.parse(execFileSync('python',[path.join(root,'docs/research/Q-13/audit/tes-sw.py'),'--archive',path.join(root,'docs/research/Q-13/audit/tes-sw-rows.tar.gz')],{maxBuffer:20e6}));
 const fresh=JSON.parse(execFileSync('python',[path.join(audit,'join-dust.py')],{maxBuffer:20e6,env:{...process.env,MARS_ROOT:root}}));
 const maps=JSON.parse(fs.readFileSync(path.join(root,'docs/research/Q-12/dust/observed-dust.json'))).maps;
 const rows=[],counts={priorReference:{total:0,knownDust:0,knownMapped:0},priorHoldout:{total:0,knownDust:0,knownMapped:0},newHoldout:{total:0,knownDust:0,knownMapped:0}};
 for(const [group0,data] of [['prior',old.rows],['new',fresh.rows]])for(const a of data){
  const group=group0==='new'?'newHoldout':a.v>=1332?'priorHoldout':'priorReference',c=counts[group];c.total++;
  const i=Math.max(0,Math.min(35,Math.floor((a.lat+90)/5))),lc=i*5-87.5,j=Math.floor(lonWrap(a.eastLon??-a.lon)/30);
  const tau=group0==='new'?(a.dustMap.known?a.dustMap.tauVisApprox:null):priorDust(maps,a.Ls,i);
  if(tau===null)continue;c.knownDust++;
  const z=bareSurface({lat:a.lat}),l=bareSurface({lat:a.lat,lonEast:a.eastLon??-a.lon});if(!z.known||!l.known)continue;c.knownMapped++;
  const k=frost.rows.reduce((best,row,k)=>delta(row[0],a.Ls)<delta(frost.rows[best][0],a.Ls)?k:best,0),prev=frost.rows[(k+frost.rows.length-1)%frost.rows.length],m=prev[1+i],fraction=m/(m+1),n=lc>0,polar=Math.abs(lc)>=50,fA=n?.39:.51,nom=polar?(n?.2:.3):.23;
  // Every surface variant uses exactly same observed tau, phase state, μ and frost area.
  const layers=[0,1].map(()=>({tauVis:tau/2,omega:.93,g:.65})),S=1,mu=a.mu;
  const refl=(A,angular=false)=>q13.directionalSW({S,mu,layers,...(angular?surf.angularAlbedo({bareAlbedo:A,frostAlbedo:fA,frostFraction:fraction})(mu):{albedo:A*(1-fraction)+fA*fraction})}).reflected;
  const p={baseline25:refl(.25),baseline25Angular:refl(.25,true),q13NominalAngular:refl(nom,true),mappedZonal:refl(z.value),mappedLocal:refl(l.value),mappedLocalAngular:refl(l.value,true),mappedLocalLow:refl(l.conditionalRange[0],true),mappedLocalHigh:refl(l.conditionalRange[1],true)};
  for(const x of Object.values(p))assert(x>=0&&x<=1);
  rows.push({group,v:a.v,i,j,I:Math.PI*.01666*1e4/a.rAU**2*a.mu,obs:a.A,p,tau,fraction});
 }
 const out={method:'All variants use same Q13 directional-beam hemispheric solver, exact observed solar μ, Q13 frozen directional last-year previous-step frost (not measured), measured dust only; coarse source figure A45, no fit; mapped region |lat|<60°, coverage>=.7, no polar interpolation. TES is near-nadir directional Lambert proxy, not hemispheric or bolometric.',mapSHA:dataSHA,inputFrostSHA:INPUT_FROST_SHA,inputs:PIN,newInputs:NEWPIN,coverage:counts,groups:{},newByProduct:{}};
 for(const key of Object.keys(counts))out.groups[key]=summarize(rows.filter(a=>a.group===key));for(const v of [1384,1106,1144,1176])out.newByProduct[v]=summarize(rows.filter(a=>a.group==='newHoldout'&&a.v===v));return out;
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url)console.log(JSON.stringify(await compare(),null,2));
