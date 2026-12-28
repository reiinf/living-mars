// Q13 limited independent shortwave score. TES directional solar bolometer
// Lambert proxy is not a measured hemispherical/Bond albedo.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {createHash} from 'node:crypto';
import {gunzipSync} from 'node:zlib';
const here=path.dirname(fileURLToPath(import.meta.url));
const bytes=p=>p.endsWith('.gz')?gunzipSync(fs.readFileSync(p)):fs.readFileSync(p);
const sha=p=>createHash('sha256').update(bytes(p)).digest('hex');
const read=p=>JSON.parse(bytes(p).toString('utf8'));
const obsFile=path.join(here,'tes-sw-summary.json'),obs=read(obsFile);
function metrics(rows,wf){
 const w=rows.map(wf),norm=w.reduce((x,y)=>x+y,0);
 const m=f=>rows.reduce((s,x,i)=>s+w[i]*f(x),0)/norm;
 return {rows:rows.length,bias:m(x=>x.err),rmse:Math.sqrt(m(x=>x.err*x.err)),MAE:m(x=>Math.abs(x.err)),
 obsMean:m(x=>x.observed),modelMean:m(x=>x.model),withinCellRangePlus05:m(x=>x.inside?1:0),
 withinNominal5PctGeometryProxy:m(x=>Math.abs(x.err)<=.05*x.observed?1:0)};
}
function evaluate(model){
 const rows=[];
 for(const [v,p] of Object.entries(obs.products)){
  for(const band of p.bands){
   if(!band.scoreEligible)continue;
   const j=Math.floor(band.Ls/10),s=model.sunBins[j].bands.find(x=>x.lat===band.latCenter);
   if(!s||!(s.incoming>0)||s.ratio==null)throw Error('missing comparable zenith/latitude row');
   if(Math.abs(s.reflected/s.incoming-s.ratio)>1e-10||Math.abs(s.reflected+s.absorbed-s.incoming)>1e-7)throw Error('nonclosing model sunlight');
   const observed=band.albedo.mean,m=s.ratio;
   rows.push({product:+v,group:p.index.group,lat:band.latCenter,ls:band.Ls,localTime:band.LT,mu:band.mu,latW:s.w,solarW:s.w*s.incoming,observed,
     model:m,err:m-observed,inside:m>=band.albedo.min-.05&&m<=band.albedo.max+.05,observedRange:[band.albedo.min,band.albedo.max],
     modelIncoming:s.incoming,modelReflected:s.reflected,modelAbsorbed:s.absorbed});
  }
 }
 const groups={};
 for(const [k,a] of [['reference',rows.filter(x=>x.group==='reference')],['holdout',rows.filter(x=>x.group==='holdout')],...Object.keys(obs.products).map(v=>[v,rows.filter(x=>x.product===+v)])]){
  groups[k]={equal:metrics(a,()=>1),area:metrics(a,x=>x.latW),solar:metrics(a,x=>x.solarW)};
 }
 const sunlit=model.sunBins.flatMap((bin,j)=>bin.bands.filter(r=>r.incoming>0&&r.ratio!=null).map(r=>({...r,j})));
 // Ls bins uneven real duration; use exact Kepler duration from 10-degree longitude edges
 // for an area*time-weighted mean over only illuminated bands (not annual full globe).
 function M(ls){const e=.0934,nu=(ls-251)*Math.PI/180,E=2*Math.atan2(Math.sqrt(1-e)*Math.sin(nu/2),Math.sqrt(1+e)*Math.cos(nu/2));return E-e*Math.sin(E);}
 function duration(j){return ((M((j+1)*10)-M(j*10))%(2*Math.PI)+2*Math.PI)%(2*Math.PI);}
 const den=sunlit.reduce((a,r)=>a+duration(r.j)*r.w,0),A=sunlit.reduce((a,r)=>a+duration(r.j)*r.w*r.ratio,0)/den;
 return {groups,annual:{bond:model.solar.bond??model.solar.effectiveBond,solar:model.solar,approxAreaTimeSunlitOnly:A,guanAnnualLambertReference:.216,
 exactBondNotObserved:true,guanScaledToThermalBalance:.24,notIndependentScaled:true},rows};
}
const dir=process.env.Q13_CARBON??[path.join(here,'../carbon'),path.join(here,'../mars-q13-carbon')].find(p=>fs.existsSync(p));
const candidates=process.argv.slice(2);
if(!candidates.length)for(const n of ['baseline','directional','paired','spectral','combined','angular','angularBoth','physical','adjusted']){const f=[path.join(dir,n+'.json'),path.join(dir,n+'.json.gz')].find(p=>fs.existsSync(p)&&fs.statSync(p).size>0);if(f)candidates.push(f);}
const outputs={};
for(const f of candidates){const d=read(f);for(const [id,m] of Object.entries(d.rows??{}))if(m.sunBins){outputs[id]={source:{filename:path.basename(f).replace(/\.gz$/,''),sha256:sha(f)},...evaluate(m)};}}
if(!outputs.baseline)throw Error('baseline required for paired gate');
const b=outputs.baseline.groups.holdout;
for(const o of Object.values(outputs)){
 const gates={};
 for(const k of ['equal','area','solar']){const q=o.groups.holdout[k];gates[k]={bias:Math.abs(q.bias)<=.04,rmse:q.rmse<=.08,noDegrade:q.rmse<=b[k].rmse+.02,inside:q.withinCellRangePlus05>=.8};gates[k].pass=Object.values(gates[k]).every(Boolean);}
 o.proxyGate={...gates,strictPhysicalGo:false,reason:'Directional finite-band near-nadir Lambert proxy versus hemispherical bolometric daily model; absolute BRDF and full-angle direct TOA data missing'};
}
console.log(JSON.stringify({protocol:'Q13 predeclared TES MY26 holdout; train/reference first two products. No fit to observations.',obsSHA:sha(obsFile),outputs},null,2));
