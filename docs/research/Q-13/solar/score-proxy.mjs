// Independent raw visible-channel TES row geometry, Q12 frozen optics & frost.
// Comparison is of a Lambert radiance proxy to hemispherical flux ratio ONLY.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import crypto from 'node:crypto';import {execFileSync} from 'node:child_process';import {gunzipSync} from 'node:zlib';import assert from 'node:assert/strict';
import {directionalSW} from './solar.mjs';import {angularAlbedo} from './surface.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),root=process.env.MARS_ROOT??[path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q12')].find(x=>fs.existsSync(path.join(x,'docs/research/Q-12/carbon/observedOptics.csv.gz')));
const audit=process.env.Q13_AUDIT??[path.resolve(here,'../audit'),path.resolve(here,'../mars-q13-audit')].find(x=>fs.existsSync(path.join(x,'tes-sw-rows.tar.gz')));
const SHA={
 'docs/research/Q-12/carbon/observedOptics.csv.gz':'6cfe89be24dc66c1f8be0eead8ba7e54664630a53a60ad5928aeaecfba9cea35',
 'docs/research/Q-12/dust/observed-dust.json':'d45902d5f8391978fcd8b31c2951d3a258e92ef17ef987e2e6379883e72ad70e',
 'docs/research/Q-12/energy/column.mjs':'817d017955b97d4d963377fe666a37c6a1a55e6bb72950033e60eaaff8c5a42a',
 'docs/research/Q-12/dust/dust.mjs':'3f8dfee3ae473ed165a0848b720ddffcaec1bdcd26917bdac892219bbfe22b56'};
const hash=b=>crypto.createHash('sha256').update(b).digest('hex');
function read(name){const b=fs.readFileSync(path.join(root,name));assert.equal(hash(b),SHA[name]);return b;}
export function lookupDust(maps,ls,i,{fallback=.5,maxGap=30,maxNearest=10}={}){
 const dup=[...maps.map(m=>({...m,ls:m.ls-360})),...maps,...maps.map(m=>({...m,ls:m.ls+360}))];const j=dup.findIndex(m=>m.ls>=ls),a=dup[j-1],b=dup[j];
 const va=a.bands[i].usableMeanTauVisLocal,vb=b.bands[i].usableMeanTauVisLocal;let val=null;
 if(va!==null&&vb!==null&&b.ls-a.ls<=maxGap)val=va+(vb-va)*(ls-a.ls)/(b.ls-a.ls);
 else if(va!==null&&ls-a.ls<=maxNearest)val=va;else if(vb!==null&&b.ls-ls<=maxNearest)val=vb;
 return {tau:val??fallback,known:val!==null};
}
const mean=a=>a.reduce((z,v)=>z+v,0)/a.length,delta=(x,y)=>Math.abs((x-y+540)%360-180),sum=a=>a.reduce((p,q)=>p+q,0);
export async function compare(){
 if(!root||!audit)throw Error('MARS_ROOT and Q13_AUDIT must point to the fixed inputs');
 const csv=gunzipSync(read('docs/research/Q-12/carbon/observedOptics.csv.gz')).toString().trim().split(/\r?\n/).slice(1).map(l=>l.split(',').map(Number)),maps=JSON.parse(read('docs/research/Q-12/dust/observed-dust.json')).maps;
 read('docs/research/Q-12/energy/column.mjs');read('docs/research/Q-12/dust/dust.mjs');
 const {radiativeColumn}=await import(pathToFileURL(path.join(root,'docs/research/Q-12/energy/column.mjs')).href),{slabSW}=await import(pathToFileURL(path.join(root,'docs/research/Q-12/dust/dust.mjs')).href);
 const archive=path.join(audit,'tes-sw-rows.tar.gz'),archiveSHA256=hash(fs.readFileSync(archive));assert.equal(archiveSHA256,'6e88aadadc58d59ff0cdbbe01828d97cefdf0f24fcf6b26f4d5b769ff2fd8ee8');
 const reducer=path.join(audit,'tes-sw.py'),reducerSHA256=hash(fs.readFileSync(reducer));assert.equal(reducerSHA256,'f4f265071f989f77840b13726e90f88afa9d1e5579113653c847401bed7b6ee7');
 const raw=JSON.parse(execFileSync('python',[reducer,'--archive',archive],{maxBuffer:10e6}));
 const recs=[];
 for(const a of raw.rows){
  const i=Math.max(0,Math.min(35,Math.floor((a.lat+90)/5))),lc=i*5-87.5;
  if(!raw.products[a.v].bands.find(b=>b.latCenter===lc)?.scoreEligible)continue;
  const j=csv.reduce((k,v,h)=>delta(v[1],a.Ls)<delta(csv[k][1],a.Ls)?h:k,0),prev=csv[(j+csv.length-1)%csv.length],mass=prev[3+i*4+3],frostFraction=mass/(1+mass),polar=Math.abs(lc)>=50,n=lc>0,bareAlbedo=polar?(n?.2:.3):.23,frostAlbedo=n?.39:.51,A=(1-frostFraction)*bareAlbedo+frostFraction*frostAlbedo;
  const {tau,known}=lookupDust(maps,a.Ls,i),dust={vis:tau,ir:0,ssa:.93,g:.65,weights:[.5,.5]},layers=[0,1].map(k=>({tauVis:tau*dust.weights[k],omega:dust.ssa,g:dust.g}));
  // Both instruments' Lambert ratio and modeled hemispheric ratio are unitless.
  // Response-weighted irradiance proxy from PDS calibration constant, NOT bolometric: .01666 W/cm²/sr.
  const incProxy=Math.PI*.01666*1e4/a.rAU**2*a.mu;
  const old=mu=>radiativeColumn(210,[200,190],1,6.1,{dust,albedo:A,epsSurface:.96,weights:[.5,.5],slabSW,mu}).reflectedSW;
  const r={fixedMu:old(.5),trueMuSymmetric:old(a.mu),directional:directionalSW({S:1,mu:a.mu,albedo:A,layers}).reflected,
   directionalAngular:directionalSW({S:1,mu:a.mu,...angularAlbedo({bareAlbedo,frostAlbedo,frostFraction})(a.mu),layers}).reflected};
  for(const z of Object.values(r))assert(z>=0&&z<=1);
  recs.push({v:a.v,band:i,cell:Math.floor(((a.lon%360)+360)%360/30),mu:a.mu,Ls:a.Ls,known,incProxy,observed:a.A,frostFraction,pred:r});
 }
 const cases=['fixedMu','trueMuSymmetric','directional','directionalAngular'];
 function score(rows){
  const byCell=new Map();for(const r of rows){const key=[r.v,r.band,r.cell].join(':');if(!byCell.has(key))byCell.set(key,[]);byCell.get(key).push(r);}
  const byBand=new Map();
  for(const rs of byCell.values()){
   const key=rs[0].v+':'+rs[0].band,cell={n:rs.length,knownFraction:mean(rs.map(x=>+x.known)),obs:mean(rs.map(x=>x.observed)),I:mean(rs.map(x=>x.incProxy)),obsRefl:mean(rs.map(x=>x.incProxy*x.observed)),pred:{}};
   for(const c of cases){cell.pred[c]={A:mean(rs.map(x=>x.pred[c])),reflected:mean(rs.map(x=>x.incProxy*x.pred[c]))};}
   if(!byBand.has(key))byBand.set(key,[]);byBand.get(key).push(cell);
  }
  const eligible=[...byBand].filter(([k,rs])=>rs.length>=6).map(([k,rs])=>{
   const [v,band]=k.split(':'),o=mean(rs.map(r=>r.obs)),I=mean(rs.map(r=>r.I)),obsRefl=mean(rs.map(r=>r.obsRefl));
   return {v,band:+band,latCenter:+band*5-87.5,cells:rs.length,knownFraction:mean(rs.map(r=>r.knownFraction)),I,obs:o,obsRefl,obsMin:Math.min(...rs.map(c=>c.obs)),obsMax:Math.max(...rs.map(c=>c.obs)),pred:Object.fromEntries(cases.map(c=>[c,{A:mean(rs.map(r=>r.pred[c].A)),refl:mean(rs.map(r=>r.pred[c].reflected))}]))};
  });
  const result={rowCount:rows.length,cells:byCell.size,bands:eligible.length,meanKnownFraction:mean(eligible.map(b=>b.knownFraction)),scores:{}};
  for(const c of cases){const e=eligible.map(b=>b.pred[c].A-b.obs),f=eligible.map(b=>b.pred[c].refl-b.obsRefl),ok=eligible.map(b=>+(b.pred[c].A>=b.obsMin-.05&&b.pred[c].A<=b.obsMax+.05));
   result.scores[c]={bias:mean(e),rmse:Math.sqrt(mean(e.map(v=>v*v))),fluxWeightedRatioBias:sum(eligible.map((b,i)=>b.I*e[i]))/sum(eligible.map(b=>b.I)),responseWeightedReflectedProxyRMSE:Math.sqrt(mean(f.map(v=>v*v))),withinCellRangePlus05:mean(ok),fluxWeightedWithinCellRangePlus05:sum(eligible.map((b,i)=>b.I*ok[i]))/sum(eligible.map(b=>b.I))};}
  return result;
 }
 return {method:'Angle-matched observation rows, same Q12 measured-optics fallback and frozen surface frost state all cases; Lambert near-nadir proxy vs modeled directional-hemispherical reflectance, NOT identical flux observation; response-weighted W/m² proxy uses PDS calibration, not bolometric.',
  archiveSHA256,reducerSHA256,sourceHashes:SHA,reference:score(recs.filter(r=>r.v<1332)),holdout:score(recs.filter(r=>r.v>=1332)),holdoutKnownDust:score(recs.filter(r=>r.v>=1332&&r.known)),
  heldoutByProduct:Object.fromEntries([1332,1357].map(v=>[v,score(recs.filter(r=>r.v===v))]))};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url)console.log(JSON.stringify(await compare(),null,2));

