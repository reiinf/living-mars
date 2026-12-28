import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';import {gzipSync,gunzipSync} from 'node:zlib';import {fileURLToPath,pathToFileURL} from 'node:url';
import {cases as bank} from './bank.mjs';import {profileColumn} from './profile.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),refs=[process.env.Q18_BASE,path.resolve(here,'../../../../docs/research/Q-17'),path.resolve(here,'../mars-live-q17/docs/research/Q-17')].filter(Boolean).find(p=>fs.existsSync(path.join(p,'model','forcing.json.gz')));
if(!refs)throw Error('Set Q18_BASE absolute path to Q-17 research folder');
const sha=x=>createHash('sha256').update(x).digest('hex'),read=(r,h)=>{const b=fs.readFileSync(path.join(refs,r));if(sha(b)!==h)throw Error('Q17 reference changed '+r);return b;},load=r=>import(pathToFileURL(path.join(refs,'model',r)));
for(const [r,h] of Object.entries({
 'model/column.mjs':'d09b2e5d68290e4e1cad02c06fb004e5a6768edd5303bd67364e2cbce473d1fe',
 'model/radiation.mjs':'355798fe1a621ab94fe9f02973a6883f9d0d8774d781c7892e5b7d3558a3ccbc',
 'model/run.mjs':'085d39506a9ef21dd6172c3129affc52c8802e47dff202ac7d3af47726dd5f67',
 'model/forcing.json.gz':'88cf26bcc897da9831c6d3ef08592962f757d65a2beef73b04943c14e08da5fb'
}))read(r,h);
const {readFixture:fixture}=await load('run.mjs'),{newColumn,step,thickness}=await load('column.mjs'),{DAY,SOL,G,SIG,CP,TR,L,dailySun,subSolar,flux,tf}=await load('radiation.mjs');
const forcing=fixture(),map=JSON.parse(read('map/sectors.json','bec7649b6e7c4086f806da44c644b23dba7d0bda58fb3d0e52ea5e11b6c1537f')),q17raw=read('model/sector-daily.json.gz','12a8c73eba0dcbe1c9afd9332e2a78c9b7aa0d02212391460bb2c57018efbd1e');
const subPath=process.env.Q18_SUBSTRATE??[path.join(here,'../map/substrate.json'),path.join(here,'../mars-q18-map/substrate.json')].find(x=>fs.existsSync(x));
const pqRaw=subPath?fs.readFileSync(subPath):null;if(pqRaw&&sha(pqRaw)!=='3b9d1874cd0d32e68709168a16c2d68bbdc1e5d805fc0782e6062e706df69387')throw Error('PQ19 substrate fixture changed');const pq=pqRaw&&JSON.parse(pqRaw).sectors;
const geo=map.sectors.map(x=>({...x,a:x.bareAlbedoCoverage*x.bareAlbedo+(1-x.bareAlbedoCoverage)*.3,I:x.thermalInertiaCoverage*x.thermalInertia+(1-x.thermalInertiaCoverage)*100,w:x.globalAreaFraction})).sort((a,b)=>a.bandIndex-b.bandIndex||a.lonEastDeg-b.lonEastDeg),sum=a=>a.reduce((s,x)=>s+x,0),mean=(bi,k)=>sum(geo.filter(x=>x.bandIndex===bi).map(x=>x[k]))/12;
export const BASE=refs,META={bank,shape:[687,24,24],geometry:geo.map(({id,latDeg,bandIndex,lonEastDeg,w})=>({id,latDeg,bandIndex,lonEastDeg,w})),Ls:forcing.ls};
export function buildCase(cfg,days=687){
 const {n,grid}=cfg,dt=DAY/n;
 const rows=geo.flatMap((m,i)=>{
  const band=m.bandIndex-6,b=forcing.bands[band],key=cfg.map==='none',avg=cfg.map==='mean'||cfg.map==='meanP',I=(key?100:avg?mean(m.bandIndex,'I'):m.I)*cfg.scaleI,a=key?.3:avg?mean(m.bandIndex,'a'):m.a,pf=key||cfg.map==='mean'?1:m.pFactorRelative;
  if(cfg.kind==='pq19'){
    if(!pq)throw Error('PQ19 substrate required');const a0=pq.find(q=>q.id===m.id);if(!a0)throw Error('missing PQ19 sector');
    const bins=a0.pq19.bins,used=sum(bins.map(b=>b.areaFraction));if(Math.abs(used-a0.pq19.supportFraction)>1e-10||used>1+1e-10)throw Error('invalid PQ19 coverage');
    const facets=bins.map(q=>({col:profileColumn({...cfg,depth:q.depthM,I:q.upperInertia,initial:b.openingGround,m:b.openingMass,dt,thickness}),i,band,w:m.w*q.areaFraction,fraction:q.areaFraction,I:q.upperInertia,a,pf}));
    if(used<1-1e-10)facets.push({col:newColumn(b.openingGround,b.openingMass,{grid,dt,inertia:I}),i,band,w:m.w*(1-used),fraction:1-used,I,a,pf});
    return facets;
  }
  const col=cfg.kind==='old'?newColumn(b.openingGround,b.openingMass,{grid,dt,inertia:I,materialDepth:cfg.depth}):profileColumn({...cfg,I,initial:b.openingGround,m:b.openingMass,dt,thickness});
  return [{col,i,band,w:m.w,fraction:1,I,a,pf}];
 });
 const total=forcing.gas0KgGlobalM2+forcing.otherIce0KgGlobalM2+sum(rows.map(r=>r.w*r.col.m)),size=days*24*24,thermal=new Uint16Array(size),bright316=cfg.kind==='pq19'?new Float64Array(size):null,brightBolo=cfg.kind==='pq19'?new Float64Array(size):null,mixedT=cfg.kind==='pq19'?new Float64Array(size):null,q17compare=cfg.kind==='old'?Array.from({length:days},()=>[]):null;
 return{cfg,rows,thermal,bright316,brightBolo,mixedT,size,total,gas:forcing.gas0KgGlobalM2,minGas:forcing.gas0KgGlobalM2,maxMass:0,maxStep:0,energy:{deltaGround:0,deltaIce:0,latent:0,solar:0,lw:0,sens:0,phaseSensible:0,residual:0},q17compare,shadowDelta:0,
 opening:{maxTemperatureShiftK:Math.max(...rows.map(r=>r.col.meta?.maxDeltaT??0)),maxAbsoluteJm2:Math.max(...rows.map(r=>Math.abs(r.col.meta?.openingDeltaJm2??0))),areaMeanGlobalJm2:sum(rows.map(r=>r.w*(r.col.meta?.openingDeltaJm2??0))),minCells:Math.min(...rows.map(r=>r.col.C.length)),maxCells:Math.max(...rows.map(r=>r.col.C.length))}};
}
const qcase={I0:'I0',Q17C0:'C0',Q17C1:'C1',Q17C3:'C3',Q17Cmean:'Cmean'};
export function run({configs=bank,days=687,out=null}={}){
 const x=configs.map(k=>buildCase(k,days)),ref=JSON.parse(gunzipSync(q17raw));
 for(let d=0;d<days;d++){
  const sun=new Map(),datum=forcing.bands.map(g=>g.rows[d]),other0=d===0?forcing.otherIce0KgGlobalM2:forcing.otherIceKgGlobalM2[d-1],other1=forcing.otherIceKgGlobalM2[d];
  for(const a of x){const {n}=a.cfg,dt=DAY/n,dk=(other1-other0)/n;if(!sun.has(n))sun.set(n,forcing.bands.map(g=>n===1?dailySun(g.meta,forcing.ls[d],d,g.rows[d][5]):subSolar(g.meta,forcing.ls[d],d,g.rows[d][5],n)));const light=sun.get(n);
   for(let s=0;s<n;s++){
    let dq=0,mi=0;for(const t of a.rows){
     const {col,i,band,w,pf}=t,v=datum[band],sw=light[band],lon=i%12,k=n===1?0:8*(s*12+lon),eps=(.96+.87*col.m)/(1+col.m),solar=flux(sw.q,k,sw.op,t.a,col.m);
     const oldT=col.T[0],z=step(col,{solar,down:v[6],H:v[3]*pf,air:v[4],Tf:tf(v[2]*pf),eps});
     dq+=w*z.dm;mi+=w*col.m;a.maxStep=Math.max(a.maxStep,Math.abs(z.residual));const e=a.energy;e.deltaGround+=w*z.dG;e.deltaIce+=w*z.dIce;e.latent+=w*z.latent;e.solar+=w*z.solar*dt;e.lw+=w*z.lw*dt;e.sens+=w*z.sens*dt;e.phaseSensible+=w*z.sensibleTransfer;e.residual+=w*z.residual;
     // Physically continuous LTST; hourly observation samples not repeated daily means.
     if(n>1){const before=24*((d+s/n)*DAY/SOL+(lon+.5)/12),after=24*((d+(s+1)/n)*DAY/SOL+(lon+.5)/12);const hr=Math.floor(before+1e-9)+1;if(hr<=after+1e-9){let f=(hr-before)/(after-before);f=Math.max(0,Math.min(1,f));const index=(d*24+i)*24+(hr%24),temp=oldT+f*(z.Ts-oldT);
     if(a.mixedT){a.mixedT[index]+=t.fraction*temp;a.bright316[index]+=t.fraction/(Math.expm1(1.438776877*316/temp));a.brightBolo[index]+=t.fraction*temp**4;}
     else a.thermal[index]=Math.round(100*temp);}}
    }
    a.gas-=dk+dq;if(a.gas<0)throw Error('finite shared CO₂ depleted');a.minGas=Math.min(a.minGas,a.gas);a.maxMass=Math.max(a.maxMass,Math.abs(a.total-a.gas-other0-(s+1)*dk-mi));
   }
   if(a.q17compare)a.q17compare[d]=a.rows.map(r=>r.col.m);
   a.shadowDelta=Math.max(a.shadowDelta,Math.abs(a.gas-forcing.gasRefKgGlobalM2[d])*G/100);
  }
 }
 const checks={};for(const a of x){
  const cfg=a.cfg,n=cfg.name,name=qcase[n],r=a.q17compare;
  // Exact prior reproductions only. New-profile seasonal mass summaries forbidden here.
  const baseline=name?Math.max(...r.flatMap((v,d)=>v.map((q,i)=>Math.abs(q-ref.cases[name].m[d][i])))):null;
  if(a.mixedT){for(let j=0;j<a.size;j++)a.thermal[j]=Math.round(a.mixedT[j]*100); }
  checks[n]={cfg,opening:a.opening,conservation:{maxMassResidualKgGlobalM2:a.maxMass,maxLocalStepResidualJm2:a.maxStep,globalEnergyResidualJm2:a.energy.residual},exactQ17RerunMaxMassErrorKgM2:baseline,thermalSamples:a.thermal.reduce((s,v)=>s+Number(v>0),0)};
  if(out){
   // Compact temperature-only artifact. Native little-endian uint16 centikelvin, with 0 missing.
   const bytes=Buffer.from(a.thermal.buffer,a.thermal.byteOffset,a.thermal.byteLength);
   checks[n].temperatureRawSHA=sha(bytes);fs.writeFileSync(path.join(out,n+'.temp.u16le.gz'),gzipSync(bytes,{level:6}));
   if(a.mixedT){for(const [kind,v] of [['B316',a.bright316],['Bbolo',a.brightBolo]]){const f=Uint16Array.from(v,x=>x?Math.round(100*(kind==='B316'?1.438776877*316/Math.log1p(1/x):x**.25)):0);const b=Buffer.from(f.buffer);checks[n][kind+'RawSHA']=sha(b);fs.writeFileSync(path.join(out,n+'.'+kind+'.u16le.gz'),gzipSync(b,{level:6}));}}
  }
 }
 return{meta:{...META,shape:[days,24,24],Ls:META.Ls.slice(0,days),bank:configs},checks};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const out=process.env.Q18_OUT??path.join(here,'work');fs.mkdirSync(out,{recursive:true});const sel=process.env.Q18_CASES?.split(','),configs=sel?bank.filter(c=>sel.includes(c.name)):bank;if(!configs.length||sel&&sel.length!==configs.length)throw Error('unknown/duplicate case');
 const r=run({configs,days:+(process.env.Q18_DAYS??687),out});fs.writeFileSync(path.join(out,'temperature-index.json'),JSON.stringify(r,null,2)+'\n');console.log('Complete temperature-only bank:',configs.length,'cases.');
}
