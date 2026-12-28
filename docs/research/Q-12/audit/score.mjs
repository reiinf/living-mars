// Q12 score at observed Ls and latitude. Two equal-pressure-mass air layers.
// Older Q11 one constant air temperature is compared to the exact same holdout and supports.
import {readFileSync as read,existsSync} from "node:fs";import {createHash} from "node:crypto";
import {resolve,dirname,join} from "node:path";import {fileURLToPath} from "node:url";
import {gunzipSync} from "node:zlib";
const here=dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(existsSync),sha=b=>createHash("sha256").update(b).digest("hex");
const obs=JSON.parse(existsSync(join(here,'profiles.json'))?read(join(here,'profiles.json')):gunzipSync(read(join(here,'profiles.json.gz')))),sum=x=>x.reduce((a,b)=>a+b,0),avg=x=>x.length?sum(x)/x.length:null,rmse=x=>Math.sqrt(avg(x.map(v=>v*v))),abs=Math.abs,rad=Math.PI/180;
const names=['verticalOnly','dustLow','dustOrdinary','dustHigh','clearPhysical','elevatedDust','cloudThin','cloudThick','observedOptics'];
const eligible=obs.profiles.filter(r=>r.quality.coverage);
function modelPath(label){
 if(label==='Q11')return find([join(here,'../../Q-11/carbon/modern-joint.csv.gz'),join(here,'../mars-live-q11/docs/research/Q-11/carbon/modern-joint.csv.gz')]);
 return find([join(here,'../carbon/'+label+'.csv.gz'),join(here,'../carbon/'+label+'.csv'),join(here,'../mars-q12-carbon/'+label+'.csv')]);
}
export function loadSeries(path){
 const b=read(path),raw=path.endsWith('.gz')?gunzipSync(b):b,lines=raw.toString().trim().split(/\r?\n/),head=lines[0].split(','),
  ny=36,old=head.length===2+ny*3;
 if(!old&&head.length!==3+ny*4)throw Error('wrong model schema '+head.length);
 if(old&&sha(raw)!=='f883b5bf45ddda2299ba3f5aa5fadf9ca0394abc55dac077b70c7f08efc17a6a')throw Error('wrong published Q11 CSV');
 const rows=lines.slice(1).map(l=>{
 const a=l.split(',').map(Number);
 if(a.length!==head.length||a.some(x=>!Number.isFinite(x)))throw Error('candidate data missing');
 const arr=[];
 for(let i=0;i<ny;i++){const j=old?2+3*i:3+4*i;
  arr.push(old?{ground:a[j],lower:a[j+1],upper:a[j+1],ice:a[j+2]}:{ground:a[j],lower:a[j+1],upper:a[j+2],ice:a[j+3]});}
 const P=old?7.500724722309291-sum(arr.map((x,i)=>x.ice*.0371*obs.bands[i].w)):a[2];
 return {ls:a[1],P,arr};
 }).sort((a,b)=>a.ls-b.ls);
 if(rows.length!==687)throw Error('unexpected year length');
 return {rows,old,SHA256:sha(raw),uncompressedSHA256:sha(raw),bytes:raw.length,head,sourceName:resolve(path).split('/').at(-1).replace(/\.gz$/,'')};
}
function spatial(row,lat){
 // Interpolate band-mean temperatures in x=sin(phi) across centers; no extrap beyond last band.
 const u=Math.sin(lat*rad),cs=obs.bands.map(b=>Math.sin(b.lat*rad));let j=cs.findIndex(x=>x>=u);
 if(j===0)return row.arr[0];if(j<0)return row.arr.at(-1);
 const a=row.arr[j-1],b=row.arr[j],f=(u-cs[j-1])/(cs[j]-cs[j-1]);
 return Object.fromEntries(Object.keys(a).map(k=>[k,a[k]+f*(b[k]-a[k])]));
}
export function sample(series,lat,ls){
 const r=series.rows;let i=r.findIndex(x=>x.ls>=ls);if(i<0)i=0;
 const a=r[(i+r.length-1)%r.length],b=r[i],span=((b.ls-a.ls+360)%360),f=((ls-a.ls+360)%360)/span;
 if(!(span>0&&f>=0&&f<=1+1e-8))throw Error('time interpolation');
 const x=spatial(a,lat),y=spatial(b,lat);
 return {...Object.fromEntries(Object.keys(x).map(k=>[k,x[k]+f*(y[k]-x[k])])),P:a.P+f*(b.P-a.P),lsWindowDeg:span};
}
export function compare(series,rows=eligible){
 const per=rows.map(o=>{
 const m=sample(series,o.lat,o.ls),l=o.layers.lower,u=o.layers.upper,c=o.layers.column,weight=l.covered+u.covered;
 if(abs(weight-c.covered)>1e-10||abs(l.integralK+u.integralK-c.integralK)>1e-9)throw Error('observed support inconsistency');
 const model={lower:m.lower,upper:m.upper,column:(m.lower*l.covered+m.upper*u.covered)/weight};
 const pBand=m.P*100*o.pFactorBand, pTopo=pBand*o.localTopoPressureRatio;
 return {id:o.id,lat:o.lat,lon:o.lon,ls:o.ls,lt:o.lt,sza:o.sza,illumination:o.illumination,MY:o.MY,stratum:o.stratum,
  topoRestricted:o.topoRestricted,terrainM:o.terrainM,bandM:o.bandM,observedPsPa:o.psPa,modelBandPsPa:pBand,conditionalLocalPsPa:pTopo,
  pressureErrorBandPct:100*(pBand/o.psPa-1),pressureErrorTopoPct:100*(pTopo/o.psPa-1),lsWindowDeg:m.lsWindowDeg,
  observed:{lower:l.meanK,upper:u.meanK,column:c.meanK},model,residual:{lower:model.lower-l.meanK,upper:model.upper-u.meanK,column:model.column-c.meanK},
  massCoverage:{lower:l.coverage,upper:u.coverage,column:c.coverage},formalEnvelopeK:{lower:l.formalCoherentEnvelopeK,upper:u.formalCoherentEnvelopeK,column:c.formalCoherentEnvelopeK}};
 });
 const stats=rs=>{
 if(!rs.length)return {n:0};
 return {n:rs.length,...Object.fromEntries(['lower','upper','column'].map(k=>{
 const e=rs.map(r=>r.residual[k]);
 return [k,{RMSE_K:rmse(e),biasK:avg(e),MAE_K:avg(e.map(abs)),maxAbsK:Math.max(...e.map(abs))}];})),
 pressure:{bandRMSE_pct:rmse(rs.map(r=>r.pressureErrorBandPct)),conditionalLocalRMSE_pct:rmse(rs.map(r=>r.pressureErrorTopoPct))}};
 };
 const by=f=>Object.fromEntries([...new Set(per.map(f))].sort().map(k=>[k,stats(per.filter(x=>f(x)===k))]));
 // Equal weight per represented stratum: averages squared errors over profiles within each cell first.
 const cell=[...new Set(per.map(r=>r.stratum))].map(k=>per.filter(r=>r.stratum===k));
 const cells={nStrata:cell.length,...Object.fromEntries(['lower','upper','column'].map(k=>[k,Math.sqrt(avg(cell.map(rs=>avg(rs.map(r=>r.residual[k]**2)))))]))};
 return {all:stats(per),equalStrataRMSE:cells,byLT:by(x=>Math.floor(x.lt/6)),byIllumination:by(x=>x.illumination),
 byLatitude:by(x=>x.stratum.split(':')[0]),bySeason:by(x=>Math.floor(x.ls/90)),topoRestricted:stats(per.filter(x=>x.topoRestricted)),
 byMarsYear:by(x=>x.MY),rows:per};
}
export function scorePaths(paths){
 const result={predeclaredGate:'Each comparable half and whole observed mass RMSE≤20K; neither half nor column degrades >5K against Q11; incomplete LT/day-night/geographic representativeness prevents full climate GO even if numerical thresholds pass.',
 observations:{n:eligible.length,coverageBy:obs.coverageBy,metadataStrata:obs.selection.metadataStrata,possible:obs.selection.possible}};
 const all={};for(const [id,p] of Object.entries(paths)){
 const serie=loadSeries(p),v=compare(serie);
 all[id]={provenance:{modelFile:serie.sourceName,sha256:serie.SHA256,uncompressedSHA256:serie.uncompressedSHA256,singleAirLayer:serie.old,uncompressedBytes:serie.bytes},...v};
 }
 const base=all.Q11.all;
 for(const [id,v] of Object.entries(all))if(id!=='Q11'){
  const errors=Object.fromEntries(['lower','upper','column'].map(k=>[k,v.all[k].RMSE_K]));
  v.gate={allRMSEwithin20:Object.values(errors).every(x=>x<=20),degradeVsQ11NoMoreThan5:Object.keys(errors).every(k=>errors[k]<=base[k].RMSE_K+5),errorChangeK:Object.fromEntries(Object.keys(errors).map(k=>[k,errors[k]-base[k].RMSE_K])),fullScientificGo:false};
 }
 return {...result,models:all};
}
if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 const args=process.argv.slice(2),paths=args.length?Object.fromEntries(args.map(x=>{const [key,...v]=x.split('=');return [key,v.join('=')];})):Object.fromEntries(['Q11',...names].map(x=>[x,modelPath(x)]).filter(x=>x[1]));
 if(!paths.Q11)throw Error('frozen Q11 comparator required');
 console.log(JSON.stringify(scorePaths(paths),null,2));
}

