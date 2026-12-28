// Dust-only Q11 shadow: same one-air-layer dynamics, finite caps, transport etc.
// Change only radiative SW partition and LW gray transmission. Preserve Q11
// surface-LW approximation (a separate limitation addressed by multilayer team).
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import crypto from 'node:crypto';import assert from 'node:assert/strict';
import {shortwave,dustLW,dustMassM2} from './dust.mjs';
const here=path.dirname(fileURLToPath(import.meta.url));
const root=process.env.MARS_ROOT??[path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q11')].find(x=>fs.existsSync(path.join(x,'docs/research/Q-11/carbon/twolayer.mjs')));
if(!root)throw Error('MARS_ROOT must be Living Mars Q11-containing checkout');
const checks={
 'docs/research/Q-11/carbon/twolayer.mjs':'b41b90cb21e3193764618fa56865d371ecaa020c8bbce9bcfeb005d1ea458024',
 'docs/research/Q-11/carbon/3135c15a.tps':'4cb4e3633d7d858e20e14c36bdec07f29b38d305884c1b80f0e3479b176ffdbf',
 'docs/research/Q-11/carbon/5091l4ba.tps':'444d8712859701afa0ca7f6f8fdbb2e67dc177f6ed803986c60158e301dd1572',
 'docs/research/Q-11/energy/modern-control.json':'cad0007baa194e2565b757f2da715d00cc2a1a18780e4ad5c3ea527061d66daa',
 'docs/research/Q-10/carbon/vl_avep.dat':'6307b96c1a211b36b5d9001a5efeeb1b6ab4407e06f95aa18d667c38c52acd30',
 'docs/research/frozen-v8/src/atmosphere.js':'5ebd91c6c79080a54dfbd085d9fa399a0e8dbad00fad67f860fb2f785e99d315',
 'assets/mola-height.bin':'991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616'};
function read(rel){let b=fs.readFileSync(path.join(root,rel));assert.equal(crypto.createHash('sha256').update(b).digest('hex'),checks[rel],rel);return b;}
export function shadowSource(source){
 const edit=(a,b)=>{assert.equal(source.split(a).length,2,'stale source '+a);source=source.replace(a,b);};
 // Explicit existing baseline vs clear optical switch. Uniform based on parameters
 // or measured-area lookup supplied by modern shadow only. No dust reservoir evolves.
 edit('const wv=i=>latentH2OW_m2?.[i]??0,pp0=partialAt(q.co2,b,n),e=alphaIR(pp0,c.tauHi);','const wv=i=>latentH2OW_m2?.[i]??0,pp0=partialAt(q.co2,b,n),e=alphaIR(pp0,c.tauHi);s.emDust??=new Float64Array(N);s.regionalOLR??=new Float64Array(N);s.regionalSW??=new Float64Array(N);');
 edit('const f=col.m/(col.m+1),sw=inc.S[i]*(1-col.ab*(1-f)-col.ai*f);s.swg[i]=(1-c.swAir)*sw;s.swa[i]=c.swAir*sw;',`const f=col.m/(col.m+1),alb=col.ab*(1-f)+col.ai*f,sw=inc.S[i]*(1-col.ab*(1-f)-col.ai*f);s.emDust[i]=e;
 if(c.dust){const p=c.dust.tauAt?c.dust.tauAt(inc.ls,i):{tau:c.dust.tauVis,observed:false};const opt={tauVis:p.tau,mu:c.dust.mu,omega:c.dust.omega,g:c.dust.g};const r=shadowSW({S:inc.S[i],albedo:alb,...opt});s.swg[i]=r.surfaceAbsorbed;s.swa[i]=r.airAbsorbed;s.emDust[i]=shadowLW({co2Emissivity:e,tauVis:p.tau,grayFactor:c.dust.grayFactor});if(c.dust.count){c.dust.count.areaTime+=g.w;c.dust.count.observedAreaTime+=p.observed?g.w:0;}}
 else {s.swg[i]=(1-c.swAir)*sw;s.swa[i]=c.swAir*sw;}`);
 edit('const g=bands[i],t=s.temp[i],a=s.ta[i],H=s.hm[i],ks=s.es[i],k=e*SIG,','const g=bands[i],e=s.emDust[i],t=s.temp[i],a=s.ta[i],H=s.hm[i],ks=s.es[i],k=e*SIG,');
 edit('const t=s.temp[i],a=s.ta[i],g=bands[i],col=cols[i],qg=','const e=s.emDust[i],t=s.temp[i],a=s.ta[i],g=bands[i],col=cols[i],qg=');
 edit('const col=cols[i],g=bands[i],t=s.temp[i],a=s.ta[i],dm=s.Dm[i],m0=col.m,oT=col.T[0];','const e=s.emDust[i],col=cols[i],g=bands[i],t=s.temp[i],a=s.ta[i],dm=s.Dm[i],m0=col.m,oT=col.T[0];');
 edit('const airDiff=s.lc[i]*((s.ta[i-1]??a)-a)+s.uc[i]*((s.ta[i+1]??a)-a);','s.regionalOLR[i]=olr;s.regionalSW[i]=solar;const airDiff=s.lc[i]*((s.ta[i-1]??a)-a)+s.uc[i]*((s.ta[i+1]??a)-a);');
 source='import {shortwave as shadowSW,dustLW as shadowLW} from '+JSON.stringify(pathToFileURL(path.join(here,'dust.mjs')).href)+';\n'+source;
 return source;
}
const raw=read('docs/research/Q-11/carbon/twolayer.mjs').toString('utf8');
const [ref,mod]=await Promise.all([import(pathToFileURL(path.join(root,'docs/research/Q-11/carbon/twolayer.mjs')).href),
 import('data:text/javascript;base64,'+Buffer.from(shadowSource(raw)).toString('base64'))]);
const mola=read('assets/mola-height.bin'),o=JSON.parse(read('docs/research/Q-11/energy/modern-control.json'));
const observedRaw=fs.readFileSync(path.join(here,'observed-dust.json')),observedSHA256='d45902d5f8391978fcd8b31c2951d3a258e92ef17ef987e2e6379883e72ad70e';assert.equal(crypto.createHash('sha256').update(observedRaw).digest('hex'),observedSHA256);const observed=JSON.parse(observedRaw),roFiles=['3135c15a.tps','5091l4ba.tps'];
read('docs/research/frozen-v8/src/atmosphere.js');
const {openAtmosphere}=await import(pathToFileURL(path.join(root,'docs/research/frozen-v8/src/atmosphere.js')).href);
const initial={...openAtmosphere(6.36,.008268,260).air,co2:2.83e16/ref.KG};
const mean=a=>a.reduce((z,v)=>z+v,0)/a.length,range=a=>[Math.min(...a),Math.max(...a)],med=a=>{let b=[...a].sort((a,b)=>a-b);return b.length%2?b[b.length>>1]:(b[b.length/2-1]+b[b.length/2])/2;};
const ad=(a,b)=>Math.abs((a-b+540)%360-180),rmse=(a,b)=>Math.sqrt(mean(a.map((x,i)=>(x-b[i])**2))),scale=a=>(Math.max(...a)-Math.min(...a))/mean(a);
const bins=(rows,fn)=>Array.from({length:36},(_,i)=>{const a=rows.filter(z=>Math.floor(z.ls/10)===i).map(fn);return a.length>=3?med(a):null;});
const obsData=read('docs/research/Q-10/carbon/vl_avep.dat').toString().trim().split(/\r?\n/).map(x=>x.trim().split(/\s+/)).filter(v=>v[0]==='VL2'&&+v[1]===2&&+v[4]>0&&v[16]==='BB'&&+v[15]>=0&&+v[15]<=.001).map(v=>({ls:+v[2],p:+v[4]}));
const obs=bins(obsData,r=>r.p);
function scorePressure(model){
 const idx=obs.map((v,i)=>v!==null&&model[i]!==null?i:-1).filter(i=>i>=0),x=idx.map(i=>model[i]),y=idx.map(i=>obs[i]),mx=mean(x),my=mean(y);
 const cov=mean(x.map((v,i)=>(v-mx)*(y[i]-my))),corr=cov/Math.sqrt(mean(x.map(v=>(v-mx)**2))*mean(y.map(v=>(v-my)**2)));const vv=idx.filter(i=>i>=9&&i<=19),i=vv.reduce((j,i)=>model[j]<model[i]?j:i),j=vv.reduce((j,i)=>obs[j]<obs[i]?j:i);
 return {validBins:idx.length,corr,modelMinimum:10*i+5,measuredMinimum:10*j+5,modelRelativeRange:scale(x),obsRelativeRange:scale(y)};
}
export function lookup(ls,i,missingTau){
 const maps=observed.maps,x=maps.findIndex(m=>m.ls>=ls),left=x===0||x<0?maps.at(-1):maps[x-1],right=x<0||x===0?maps[0]:maps[x];
 let L=left.ls,R=right.ls;if(R<L){if(ls>=L)R+=360;else L-=360;}
 const a=left.bands[i].usableMeanTauVisLocal,b=right.bands[i].usableMeanTauVisLocal;
 if(a===null||b===null||R-L>25)return {tau:missingTau,observed:false};
 return {tau:a+(b-a)*(ls-L)/(R-L),observed:true};
}
export function run(cfg){
 const s=mod.init2(mola,initial,{depthScale:2,iceInertia:800,D0:.015,Dpower:1,orbit:'modern',...cfg});
 const rows=[];let totalMass=0;
 for(let j=0;j<12*mod.YEAR/s.c.dt;j++){
  const ls=mod.step2(s);if(j<11*mod.YEAR/s.c.dt)continue;
  const ci=mod.caps(s),dist=[0,0];for(let i=0;i<s.N;i++){let b=s.bands[i],h=b.lat>0?0:1,edge=h?73:75;const lo=Math.min(Math.abs(b.lo),Math.abs(b.hi)),hi=Math.max(Math.abs(b.lo),Math.abs(b.hi)),r=Math.PI/180;
    if(lo<edge)dist[h]+=s.cols[i].m*b.w*.0371*(Math.sin(Math.min(edge,hi)*r)-Math.sin(lo*r))/(Math.sin(hi*r)-Math.sin(lo*r));}
  rows.push({ls,ci,p:mod.sumQ(s.q),dist,air:Array.from(s.air),ground:s.cols.map(c=>c.T[0]),olr:Array.from(s.regionalOLR),F:s.lastFlux});
 }
 const capsPeak=[0,1].map(i=>{let z=rows.reduce((z,n)=>z.ci[i]>n.ci[i]?z:n);return {peakE15:z.ci[i]*mod.KG/1e15,ls:z.ls,portionEquatorward:z.ci[i]?z.dist[i]/z.ci[i]:null};});
 const pressureHold=scorePressure(bins(rows,r=>r.p)),p2=v=>v.corr>=.85&&ad(v.modelMinimum,v.measuredMinimum)<=15&&Math.abs(v.modelRelativeRange-v.obsRelativeRange)<=.06;
 const nearest=ls=>rows.reduce((a,b)=>ad(a.ls,ls)<ad(b.ls,ls)?a:b),iLat=lat=>Math.max(0,Math.min(s.N-1,Math.floor((lat+90)/180*s.N)));
 const olr=mean(rows.map(r=>r.F.olr)),absorbed=mean(rows.map(r=>r.F.absorbed)),airAbs=mean(rows.map(r=>r.F.heat??0));
 const interp=(x,lat)=>{let i=s.bands.findIndex(v=>v.lat>=lat);if(i===0)return x[0];if(i<0)return x.at(-1);let f=(lat-s.bands[i-1].lat)/(s.bands[i].lat-s.bands[i-1].lat);return x[i-1]*(1-f)+x[i]*f;};
 const zoneSeason=[0,1,2,3].map(qtr=>s.bands.map((g,i)=>mean(rows.filter(r=>Math.floor(r.ls/90)===qtr).map(r=>r.olr[i]))));
 const modRows=o.rows.map(row=>({lat:row[0],mod:zoneSeason.map(v=>interp(v,row[0])),obs:row.slice(1,5)}));
 const OLRholdout=rmse(modRows.flatMap(r=>r.mod.slice(2)),modRows.flatMap(r=>r.obs.slice(2)));
 const ro=roFiles.map(file=>{
   const lines=read('docs/research/Q-11/carbon/'+file).toString().trim().split(/\r?\n/).filter(z=>z.trim()),h=lines[0].split(','),z=lines.slice(1).map(l=>l.split(',').map(Number)),ps=+h[16],pHead=z[0][4],last=z.at(-1),d=z.map(r=>[r[4],r[6]]);
   let E=(ps-pHead)*d[0][1]+last[4]*last[6];for(let i=1;i<d.length;i++)E+=(d[i-1][0]-d[i][0])*(d[i-1][1]+d[i][1])/2;
   return {file,ls:+h[13],lat:+h[7],localTime:+h[20],psPa:ps,observedColT:E/ps,modelColT:nearest(+h[13]).air[iLat(+h[7])],coverage:(pHead-last[4])/ps};
 });
 const pass={south:Math.abs(capsPeak[1].peakE15-6.6)<=.6&&ad(capsPeak[1].ls,160)<=15,north:Math.abs(capsPeak[0].peakE15-3.5)<=.875&&ad(capsPeak[0].ls,340)<=20,mola:capsPeak.every(v=>v.portionEquatorward>.5),pressure:p2(pressureHold),olrAnnual:Math.abs(olr-111.7)<=2.4,olrRegional:OLRholdout<=10};
 return {cfg,capsPeak,pressureHold,ro,rmseRO:rmse(ro.map(a=>a.modelColT),ro.map(a=>a.observedColT)),OLRholdout,olr,absorbed,pass,
  maxClosure:s.maxClosure,maxLocal:s.maxLocal,maxMassErrorMbarEq:s.maxME,pressureRange:range(rows.map(r=>r.p)),annualGround:mean(rows.map(r=>r.ground.reduce((a,b,i)=>a+b*s.bands[i].w,0)))};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 // Prove the exact old path against untouched code, 687 daily steps.
 const A=ref.init2(mola,initial),B=mod.init2(mola,initial);
 for(let i=0;i<687;i++){ref.step2(A);mod.step2(B);assert.deepEqual(A.q,B.q);assert.deepEqual(A.air,B.air);assert.deepEqual(A.cols,B.cols);assert.deepEqual(A.lastFlux,B.lastFlux);}
 let rows={};
 const nominal={mu:.5,omega:.93,g:.65,grayFactor:1};
 const cfgs={Q11:{},clear:{dust:{tauVis:0,...nominal}},low:{dust:{tauVis:.2,...nominal}},middle:{dust:{tauVis:.5,...nominal}},high:{dust:{tauVis:.7,...nominal}},
  lowLW:{dust:{tauVis:.5,...nominal,grayFactor:.5}},noLW:{dust:{tauVis:.5,...nominal,grayFactor:0}},
  verticalMu1:{dust:{tauVis:.5,...nominal,mu:1}},
  observedFallbackLow:{dust:{...nominal,missingTau:.2,tauAt:(ls,i)=>lookup(ls,i,.2),count:{areaTime:0,observedAreaTime:0}}},
  observedFallbackHigh:{dust:{...nominal,missingTau:.7,tauAt:(ls,i)=>lookup(ls,i,.7),count:{areaTime:0,observedAreaTime:0}}}};
 for(const [id,cfg] of Object.entries(cfgs)){rows[id]=run(cfg);assert(rows[id].maxMassErrorMbarEq<1e-8);console.error(id,'RO',rows[id].rmseRO,'OLR',rows[id].olr,'heldout OLR',rows[id].OLRholdout);}
 console.log(JSON.stringify({reference:'dd2184e3734dcb47de5152408c1cabcce8b8e88b',checks,observedSHA256,scope:'modern only; Q11 one-air-layer dust-only shadow (retains old surface-LW treatment); no atmospheric profile, no fit, no canon; corrected RO Ls/LT from documented header positions 13/20; fixed μ and gray are sensitivity',rows},null,2));
}

