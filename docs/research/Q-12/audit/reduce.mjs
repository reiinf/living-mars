// Q12 independent MGS/RSS holdout reduction. Use pressure mass, not geometric altitude average.
// No interpolation outside observed support, no substitute if retrieval fails.
import {readFileSync as read,existsSync} from "node:fs";
import {createHash} from "node:crypto";import {gunzipSync} from "node:zlib";
import {join,resolve,dirname} from "node:path";
import {fileURLToPath} from "node:url";
const here=dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(existsSync),sha=b=>createHash("sha256").update(b).digest("hex");
export const g=3.71,R=3389500,A=4*Math.PI*R**2;
const mean=a=>a.reduce((x,y)=>x+y,0)/a.length,sum=a=>a.reduce((x,y)=>x+y,0),min=x=>Math.min(...x),max=x=>Math.max(...x);
const abs=Math.abs,clamp=(v,l,h)=>Math.max(l,Math.min(h,v)),cyc=(a,b)=>abs(((a-b+540)%360)-180);
const LT=(a,b)=>abs(((a-b+36)%24)-12);
const q12={MOLA_SHA:'991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616'};
export function integral(points,lo,hi){
 // ordered ascend x=P/Ps. Exact linear interpolation in mass coordinate.
 if(!(lo>=0&&hi>lo&&hi<=1))throw Error('layer boundaries');
 let covered=0,total=0,sig=0,sigmaKnown=true;
 for(let i=1;i<points.length;i++){
  const a=points[i-1],b=points[i],left=Math.max(lo,a[0]),right=Math.min(hi,b[0]);
  if(!(b[0]>a[0]))throw Error('non-monotone pressure grid');
  if(right<=left)continue;
  const f=(left-a[0])/(b[0]-a[0]),h=(right-a[0])/(b[0]-a[0]),tol=right-left;
  const at=k=>[a[k]+(b[k]-a[k])*f,a[k]+(b[k]-a[k])*h];
  covered+=tol;total+=tol*mean(at(1));
  if(a[2]===null||b[2]===null)sigmaKnown=false;else sig+=tol*mean(at(2));
 }
 return {lo,hi,covered,coverage:covered/(hi-lo),meanK:covered?total/covered:null,integralK:total,
  formalTUncertaintyK:sigmaKnown&&covered?sig/covered:null};
}
export function normalized(rows,ps,sigmaPs=0,z=0){
 const denom=ps-z*sigmaPs;if(!(denom>0))return null;
 const pp=rows.map(r=>[(r.p+z*(r.sigmaP??0))/denom,r.T,r.sigmaT,r.lat,r.lon,r.radius]);
 if(pp.some(r=>!Number.isFinite(r[0])||r[0]<0))return null;
 pp.reverse();for(let i=1;i<pp.length;i++)if(!(pp[i][0]>pp[i-1][0]))return null;
 return pp;
}
function layerStats(rows,ps,sigP){
 const points=normalized(rows,ps,sigP,0);if(!points)throw Error('pressure order');
 const variants=[normalized(rows,ps,sigP,-1),normalized(rows,ps,sigP,1)];
 return {points:points.map(p=>p.slice(0,3)),layers:[[.5,1],[0,.5],[0,1]].map(([lo,hi])=>{
  const a=integral(points,lo,hi),b=variants.map(v=>v?integral(v,lo,hi).meanK:null),
   pressureSensitivityK=b.every(Number.isFinite)&&Number.isFinite(a.meanK)?Math.max(...b.map(v=>abs(v-a.meanK))):null;
  return {...a,pressureSensitivityK,formalCoherentEnvelopeK:pressureSensitivityK!==null&&a.formalTUncertaintyK!==null?a.formalTUncertaintyK+pressureSensitivityK:null,
    missingMassFraction:1-a.coverage};
 })};
}
function loadMola(){
 const p=find([join(here,'../../../../assets/mola-height.bin'),join(here,'../mars-live-q11/assets/mola-height.bin')]);
 if(!p)throw Error('missing MOLA height map');
 const b=read(p);if(sha(b)!==q12.MOLA_SHA||b.length!==720*360)throw Error('MOLA hash/length');
 return b;
}
export function terrain(b,lat,lon){
 const wrap=(v,m)=>((v%m)+m)%m,x=wrap(lon+180,360)*2-.5,y=clamp((90-clamp(lat,-90,90))*2-.5,0,359),ix=Math.floor(x),iy=Math.floor(y),fx=x-ix,fy=y-iy,
 v=(r,c)=>125*b[r*720+wrap(c,720)]-10000;
 const h=(v(iy,ix)*(1-fx)+v(iy,ix+1)*fx)*(1-fy)+(v(Math.min(359,iy+1),ix)*(1-fx)+v(Math.min(359,iy+1),ix+1)*fx)*fy;
 return h;
}
export function bands(b){
 const arr=[];for(let i=0;i<36;i++){const lo=-90+i*5,hi=lo+5,w=(Math.sin(hi*Math.PI/180)-Math.sin(lo*Math.PI/180))/2;
 let z=0,d=0;for(let y=(90-hi)*2;y<(90-lo)*2;y++){let m=0;for(let x=0;x<720;x++)m+=125*b[y*720+x]-10000;
 const f=Math.cos((90-(y+.5)/2)*Math.PI/180);z+=f*m/720;d+=f;}
 arr.push({lo,hi,lat:lo+2.5,w,z:z/d});}
 const norm=sum(arr.map(x=>x.w*Math.exp(-x.z/10300)));
 return arr.map(x=>({...x,pFactor:Math.exp(-x.z/10300)/norm}));
}
export function parseProfile(bytes,meta,terrainZ,band){
 const lines=bytes.toString("ascii").trim().split(/\r?\n/),h=lines[0].split(','),head={
 time:h[2],lat:+h[7],lon:+h[9],psPa:+h[16],sigmaPsPa:+h[17],ls:+h[13],lt:+h[20],sza:+h[21],radiusM:+h[14]};
 if(h.length!==29||head.time!==meta.occultationUTC||abs(head.lat-meta.lat)>.01||cyc(head.lon,meta.lon)>.01||cyc(head.ls,meta.ls)>.011||LT(head.lt,meta.lt)>.0011||abs(head.sza-meta.sza)>.011||abs(head.psPa-meta.psPa)>.02||abs(head.sigmaPsPa-meta.sigmaPsPa)>.02)throw Error('header/OCS mismatch '+JSON.stringify(head));
 const rows=lines.slice(1).map(l=>{
 const x=l.split(',').map(Number);
 if(x.length!==10||x.some(v=>!Number.isFinite(v))||!(x[4]>0&&x[6]>=90&&x[6]<=400)||!Number.isFinite(x[0]))throw Error('invalid retrieval row');
 return {radius:x[0],lat:x[1],lon:x[2],p:x[4],sigmaP:x[5]>=0?x[5]:null,T:x[6],sigmaT:x[7]>=0?x[7]:null};});
 if(rows.length!==meta.nRows)throw Error('row count mismatch '+rows.length+' '+meta.nRows);
 const {points,layers}=layerStats(rows,meta.psPa,meta.sigmaPsPa),
 [lower,upper,column]=layers;
 const covered=lower.coverage>=.8&&upper.coverage>=.8&&column.coverage>=.85;
 const latSpan=max(rows.map(r=>abs(r.lat-meta.lat))),lonSpan=max(rows.map(r=>cyc(r.lon,meta.lon)));
 const illumination=meta.sza<85?'day':meta.sza>95?'night':'twilight';
 return {...meta,nRows:rows.length,terrainM:terrainZ,bandM:band.z,bandIndex:Math.round((band.lo+90)/5),pFactorBand:band.pFactor,
  localTopoPressureRatio:Math.exp(-(terrainZ-band.z)/10300),topoRestricted:abs(terrainZ-band.z)<=1000,latSpanDeg:latSpan,lonSpanDeg:lonSpan,illumination,
  points,layers:{lower,upper,column},quality:{coverage:covered,formalSigmaT:!rows.some(r=>r.sigmaT===null),formalSigmaP:!rows.some(r=>r.sigmaP===null),sameBandAtAllRadii:latSpan<2.5}};
}
export function groupCounts(rows,key){const d={};for(const r of rows){const k=key(r);d[k]=(d[k]??0)+1;}return d;}
// Portable exact raw archive; plain raw files in working research also accepted.
// Read only deterministic ustar names, never extract arbitrary paths.
export function readRawArchive(p){
 const z=gunzipSync(read(p)),map=new Map();let i=0;
 while(i+512<=z.length){
  const h=z.subarray(i,i+512);if(h.every(v=>v===0))break;
  const name=h.subarray(0,100).toString('ascii').replace(/\0.*$/,''),
   size=parseInt(h.subarray(124,136).toString('ascii').replace(/\0.*$/,'').trim(),8);
  if(!/^[a-z0-9]+\.tps$/.test(name)||!Number.isSafeInteger(size)||size<=0||i+512+size>z.length||map.has(name))throw Error('invalid raw profile archive');
  map.set(name,z.subarray(i+512,i+512+size));i+=512+Math.ceil(size/512)*512;
 }return map;
}
export function reduce(){
 const manifest=JSON.parse(read(join(here,'raw-manifest.json'))),selected=JSON.parse(read(join(here,'selected.json'))),b=loadMola(),g=bands(b),hashes=new Map(manifest.map(x=>[x.id,x]));
 const profiles=[],rejects=[],archivePath=join(here,'raw-profiles.tar.gz'),archive=existsSync(archivePath)?readRawArchive(archivePath):null;
 for(const a of selected.selected){
  const rr=hashes.get(a.id);if(!rr?.sha256){rejects.push({id:a.id,why:'acquisition failure',detail:rr?.error});continue;}
  const bytes=archive?archive.get(a.id):read(join(here,'raw',a.id));if(!bytes)throw Error('missing archived PDS '+a.id);if(sha(bytes)!==rr.sha256||bytes.length!==rr.bytes)throw Error('PDS bytes changed '+a.id);
  try{
   const i=Math.min(35,Math.max(0,Math.floor((a.lat+90)/5))),r=parseProfile(bytes,a,terrain(b,a.lat,a.lon),g[i]);profiles.push(r);
   if(!r.quality.coverage)rejects.push({id:a.id,why:'incomplete pressure support',coverage:Object.fromEntries(Object.entries(r.layers).map(([k,v])=>[k,v.coverage]))});
  }catch(e){rejects.push({id:a.id,why:String(e)});}
 }
 const good=profiles.filter(x=>x.quality.coverage);
 return {scope:'stratified independently selected MGS RSS T-P radio occultations, not a diurnal or uniformly global sample. Raw source Ps defines mass; no missing p endpoint extrapolation.',
  selection: {n: selected.nChosen,metadataStrata: selected.eligibleStrata,possible:80,rawIndexSHA:selected.index.sha256,rawCatalogSHA:selected.catalog.sha256},
  eligible:good.length,parsed:profiles.length,rejects,coverageBy:{illumination:groupCounts(good,r=>r.illumination),LT:groupCounts(good,r=>Math.floor(r.lt/6)),latitude:groupCounts(good,r=>r.stratum.split(':')[0]),season:groupCounts(good,r=>Math.floor(r.ls/90)),topoRestricted:good.filter(r=>r.topoRestricted).length},
  bands:g,profiles};
}
if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url))console.log(JSON.stringify(reduce(),null,2));

