import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
import {project,Q11,surfaceState,angularAlbedo,prepareDailySW,prepareFrozenLW,init3} from './solver.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),find=(...p)=>p.find(x=>fs.existsSync(x)),q11path=path.join(project,'docs/research/Q-11/carbon/run.mjs');
const {canonicalQ,mola}=await import(pathToFileURL(q11path).href);
const {KG,pp,parts,sumQ,mesh,geometry,sun,mol}=Q11;
const {observedOptics}=await import(pathToFileURL(path.join(project,'docs/research/Q-12/carbon/observed-optics.mjs')).href);
export const baseCfg={legacySW:null,directional:true,spectral:true,opticalLag:true,angularSurface:true};
export const initialQ={...canonicalQ,co2:2.83e16/KG};
export const bands=mesh(mola,36),columns=init3(mola,initialQ,{...baseCfg,orbit:'modern'}).cols;
export const readFixture=f=>JSON.parse((f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f)).toString());
export const prior=readFixture(path.join(project,'docs/research/Q-13/carbon/paired.json.gz'));
export const priorSHA=prior.rows.spectral.seriesSHA256;
export function getCSV(f=process.env.Q13_CSV??find(path.join(project,'docs/research/Q-13/carbon/spectral.csv'),path.join(here,'../mars-q13-carbon/spectral.csv'))){
 if(!f)throw Error('Missing Q13 spectral.csv; regenerate published Q13 run.mjs paired before fixed-state test.');
 const raw=f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f);const sha=createHash('sha256').update(raw).digest('hex');
 if(sha!==priorSHA)throw Error('Q13 spectral CSV differs from exact published series');
 return raw.toString().trim().split(/\r?\n/).slice(1).map(l=>l.split(',').map(Number));
}
export function controls(){return{
 baseline:{},
 bareUncertaintyLow:{surfaceOptics:x=>({bareAlbedo:.9*x.bareAlbedo})},
 bareUncertaintyHigh:{surfaceOptics:x=>({bareAlbedo:1.1*x.bareAlbedo})},
 // Attribution bounds only: not proposed physical climate models.
 opticallyNoFrost:{surfaceOptics:()=>({frostFraction:0})},
 lowBareNoFrostBound:{surfaceOptics:x=>({bareAlbedo:.9*x.bareAlbedo,frostFraction:0})},
 blackBareBound:{surfaceOptics:()=>({bareAlbedo:0})},
};}
const bmean=v=>bands.reduce((z,g,i)=>z+g.w*v[i],0),mean=a=>a.reduce((x,y)=>x+y,0)/a.length;
const round=x=>Number(x.toPrecision(14));
export function fixed(rows,cases=controls(),{lw=true,recordDaily=false}={}){
 const names=Object.keys(cases),out=Object.fromEntries(names.map(k=>[k,{sums:[0,0,0,0,0,0,0],n:0,maxClosureWm2:0,maxOLRClosure:0,perSeason:Array.from({length:4},()=>({n:0,sums:[0,0,0,0,0,0,0]})),lat:Array.from({length:36},()=>({R:0,S:0,T:0,f:0,n:0}))}]));
 const o=observedOptics(),last=[];
 // Published daily CSV rounded to 1e-6; skip first row rather than wrap end of year
 // as previous opening; exact same frozen rounded states between all cases.
 for(let j=1;j<rows.length;j++){
  const r=rows[j],p0=rows[j-1],orb=geometry(j+.5,'modern'),inc=sun(bands,j,'modern',1),ls=r[1],q={...initialQ,co2:p0[2]-parts(initialQ).b},pco=pp(q),meanMolarMass=sumQ(q)/Object.entries(q).reduce((a,[k,v])=>a+v/mol[k],0)/1000;
  let fields={};if(recordDaily)for(const k of names)fields[k]=[];
  const v=Object.fromEntries(names.map(k=>[k,new Float64Array(7)]));
  for(let i=0;i<36;i++){
   const g=bands[i],m=p0[3+4*i+3],col={...columns[i],m},P=p0[2]*g.pFactor,pc=pco*g.pFactor,Ts=r[3+4*i],Ta=r.slice(4+4*i,6+4*i),openingTa=p0.slice(4+4*i,6+4*i),base=o.fn({ls,lat:g.lat,pMbar:P}).dust;
   const solarCache=new Map(),thermalCache=new Map();
   for(const k of names){
    const c=cases[k],st=surfaceState(g,col,ls,c),dust=c.dustOverride?.({...base,lat:g.lat,ls})??base,
    layers=dust.weights.map(w=>({tauVis:dust.vis*w,omega:dust.ssa,g:dust.g}));
    const key=JSON.stringify(layers);
    let prep=solarCache.get(key);
    if(!prep){prep=prepareDailySW({band:g,declinationRad:orb.decl,Snormal:orb.S,layers,normalizeTo:inc.S[i]});solarCache.set(key,prep);}
    const A=angularAlbedo(st),s=prep(A);let olr=0;
    if(lw){
     const key=JSON.stringify([st.eps,dust.vis,dust.weights]);
     let ir=thermalCache.get(key);if(!ir){ir=prepareFrozenLW(pc,{pressureMbar:P,weights:[.5,.5],meanMolarMass,dust,epsSurface:st.eps,opacityTemperatures:openingTa}).evaluate(Ts,Ta);thermalCache.set(key,ir);}
     olr=ir.olr;out[k].maxOLRClosure=Math.max(out[k].maxOLRClosure,Math.abs(ir.residual));
    }
    const a=[s.incoming,s.reflected,s.surfaceAbsorbed,s.layerAbsorbed[0],s.layerAbsorbed[1],olr,st.frostFraction],w=g.w;
    for(let n=0;n<a.length;n++)v[k][n]+=w*a[n];
    const record=out[k].lat[i];record.R+=a[1];record.S+=a[0];record.T+=a[2];record.f+=a[6];record.n++;
    out[k].maxClosureWm2=Math.max(out[k].maxClosureWm2,Math.abs(a[0]-a[1]-a[2]-a[3]-a[4]));
    if(recordDaily)fields[k].push({ls,lat:g.lat,pMbar:P,CO2iceKgM2:m,sw:s.reflected,eps:st.eps,st});
   }
  }
  for(const k of names){const b=out[k],z=b.perSeason[Math.floor(ls/90)];for(let n=0;n<7;n++){b.sums[n]+=v[k][n];z.sums[n]+=v[k][n];}b.n++;z.n++;}
  if(recordDaily)last.push(fields);
 }
 const unpack=b=>{const [incoming,reflected,surface,lower,upper,olr,frost]=b.sums.map(x=>x/b.n);return {n:b.n,incoming,reflected,ASR:incoming-reflected,surfaceAbsorbed:surface,lowerAbsorbed:lower,upperAbsorbed:upper,olr:lw?olr:null,meanFrostOpticalWeight:frost,bond:reflected/incoming};};
 return {method:'Q13 published spectral daily last-year rounded states, previous-day surface mass and pressure/air opacities, same new temperatures, first day excluded; instantaneous differences only, never a projected climate',sourceSHA:priorSHA,priorOpening:prior.rows.spectral.openingDigest,days:rows.length-1,results:Object.fromEntries(names.map(k=>{const z=out[k],s=unpack(z);return [k,{...s,maxClosureWm2:z.maxClosureWm2,maxOLRClosure:z.maxOLRClosure,season:z.perSeason.map(unpack),latitude:z.lat.map((x,i)=>({lat:bands[i].lat,incoming:x.S/x.n,reflected:x.R/x.n,surfaceAbsorbed:x.T/x.n,meanFrostOpticalWeight:x.f/x.n}))}]})),...(recordDaily?{daily:last}:{})};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const rows=getCSV();console.log(JSON.stringify(fixed(rows,controls(),{lw:false}),null,2));
}
