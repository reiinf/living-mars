
import fs from 'node:fs'; import path from 'node:path'; import {gunzipSync} from 'node:zlib'; import {fileURLToPath,pathToFileURL} from 'node:url';
import {KG,G,SIG,mesh,pp,alphaIR} from './twolayer.mjs';import {canonicalQ,mola} from './run.mjs';
const a=mesh(mola,36),sum=x=>x.reduce((z,v)=>z+v,0),mean=z=>sum(z)/z.length;
const interp=(x,lat)=>{let i=a.findIndex(v=>v.lat>=lat);if(i===0)return x[0];if(i<0)return x.at(-1);let f=(lat-a[i-1].lat)/(a[i].lat-a[i-1].lat);return x[i-1]*(1-f)+x[i]*f;};
export function check(input,obs){
 // CSV is rounded. Reconstruct lagged radiative coefficients from previous timestamp of steady annual cycle;
 // (uses no second energy balance, no new fitting). Within-step Q11 daily lag for p, surface frost optical cover.
 const rows=input.trim().split(/\r?\n/).slice(1).map(z=>z.split(',').map(Number)),all=[],group=[[],[],[],[]];
 for(let j=0;j<rows.length;j++){
  const z=rows[j],b=rows[(j+rows.length-1)%rows.length],q=2.83e16/KG-a.reduce((z1,g,i)=>z1+G/100*g.w*b[2+3*i+2],0),eps=alphaIR(pp({...canonicalQ,co2:q}));
  const OLR=a.map((g,i)=>{const [Ts,Ta]=z.slice(2+3*i,4+3*i),m=b[4+3*i],f=m/(m+1),em=.96*(1-f)+(g.lat>0?.84:.87)*f;return (1-eps)*SIG*em*Ts**4+eps*SIG*Ta**4;});
  let season=Math.floor(z[1]/90);group[season].push(OLR);all.push(OLR);
 }
 const avgBands=r=>a.map((_,i)=>mean(r.map(v=>v[i]))),s=group.map(avgBands),annual=avgBands(all),areaMean=x=>sum(x.map((v,i)=>v*a[i].w)),obsRows=obs.rows.map(row=>({lat:row[0],mod:s.map(v=>interp(v,row[0])),obs:row.slice(1,5)}));
 const error=(x,y)=>Math.sqrt(mean(x.map((z,i)=>(z-y[i])**2))),v=obsRows.flatMap(r=>r.mod.slice(2)),o=obsRows.flatMap(r=>r.obs.slice(2)),rmse=error(v,o);
 return {scope:'digitized primary TES zonal OLR, independently sourced by Q11-energy; no fitting; diagnostic sameD',annual:areaMean(annual),globalSeason:s.map(areaMean),annualObserved:obs.globalAnnual,seasonObserved:obs.globalSeason,seasonSE:obs.globalSeasonSE,rows:obsRows,holdoutRMSE:rmse,threshold:10,pass:rmse<=10};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const here=path.dirname(fileURLToPath(import.meta.url));
 const obs=JSON.parse(fs.readFileSync(process.env.Q11_OLR||[path.join(here,'../energy/modern-control.json'),path.join(here,'../mars-q11-energy/modern-control.json')].find(x=>fs.existsSync(x))));
 const csv=process.argv[2]||[path.join(here,'modern-joint.csv'),path.join(here,'modern-joint.csv.gz')].find(x=>fs.existsSync(x));
 const raw=fs.readFileSync(csv);console.log(JSON.stringify(check((csv.endsWith('.gz')?gunzipSync(raw):raw).toString('utf8'),obs),null,2));
}

