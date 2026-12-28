import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
const here=path.dirname(fileURLToPath(import.meta.url)),find=(...p)=>p.find(x=>p&&fs.existsSync(x));
export const project=[process.env.MARS_Q16_ROOT,path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q15')].find(p=>p&&fs.existsSync(path.join(p,'docs/research/Q-11/carbon/twolayer.mjs')));
const q11=await import(pathToFileURL(path.join(project,'docs/research/Q-11/carbon/twolayer.mjs')).href);
const {G,A,KG,mesh}=q11,mola=fs.readFileSync(path.join(project,'assets/mola-height.bin')),bands=mesh(mola,36);
export const sourceSHA='3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0';
export function rowsFrom(f=process.env.Q15_CSV??find(path.join(here,'../mars-q15-carbon/verticalSW.csv'),path.join(project,'docs/research/Q-15/carbon/verticalSW.csv'))){
 if(!f)throw Error('Missing published Q15 series; regenerate Q15 climate first');
 const raw=f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f);
 if(createHash('sha256').update(raw).digest('hex')!==sourceSHA)throw Error('Q15 series changed');
 return raw.toString().trim().split(/\r?\n/).slice(1).map(l=>l.split(',').map(Number));
}
export function mass(rows){
 const data=rows.map(r=>{
  const c=[0,0];for(let i=0;i<36;i++)c[bands[i].lat>0?0:1]+=A*bands[i].w*r[6+4*i]/1e15;
  return {day:r[0],ls:r[1],dryMbar:r[2],capN_E15kg:c[0],capS_E15kg:c[1],capTotal_E15kg:c[0]+c[1]};
 });
 const extremum=(key,fn)=>data.reduce((best,r)=>fn(r[key],best[key])?r:best),summarize=key=>{
  const max=extremum(key,(a,b)=>a>b),min=extremum(key,(a,b)=>a<b);
  return{max:max[key],maxDay:max.day,maxLs:max.ls,min:min[key],minDay:min.day,minLs:min.ls,winterSwing:max[key]-min[key],dryMbarAtPeak:max.dryMbar,otherCapAtPeak:key==='capN_E15kg'?max.capS_E15kg:key==='capS_E15kg'?max.capN_E15kg:null};
 };
 const north=summarize('capN_E15kg'),south=summarize('capS_E15kg'),total=summarize('capTotal_E15kg'),press=summarize('dryMbar');
 // Additional independent finite-inventory rule: seasonal component by belt,
 // subtract each belt's annual minimum (not merely simultaneous hemispheric min).
 const perBand=bands.map((g,i)=>{const a=rows.map(r=>r[6+4*i]);return{lat:g.lat,areaWeight:g.w,min:Math.min(...a),max:Math.max(...a),peakE15kg:A*g.w*Math.max(...a)/1e15,perennialE15kg:A*g.w*Math.min(...a)/1e15};});
 const residual=[0,0];for(const g of perBand)residual[g.lat>0?0:1]+=g.perennialE15kg;
 const seasonalN=north.max-residual[0],seasonalS=south.max-residual[1];
 const rad=Math.PI/180,byMask=[45,50,55,60,65,70,73,75,80,85].map(edge=>{
  const share=bands.map(g=>{const lo=Math.min(Math.abs(g.lo),Math.abs(g.hi)),hi=Math.max(Math.abs(g.lo),Math.abs(g.hi));return hi<=edge?0:lo>=edge?1:(Math.sin(hi*rad)-Math.sin(edge*rad))/(Math.sin(hi*rad)-Math.sin(lo*rad));});
  const series=rows.map(r=>{const z=[0,0];for(let i=0;i<36;i++)z[bands[i].lat>0?0:1]+=A*bands[i].w*share[i]*r[6+4*i]/1e15;return z;});
  const peaks=[0,1].map((h,i)=>{const max=Math.max(...series.map(z=>z[h])),min=Math.min(...series.map(z=>z[h])),j=series.findIndex(z=>z[h]===max),day=(i?south:north).maxDay-1;return{peak:max,min,seasonalSwing:max-min,peakLs:rows[j][1],massAtFullHemispherePeak:series[day][h]};});
  return{edge,north:peaks[0],south:peaks[1]};
 });
 // Primary source masks/epochs locked by independent audit, not chosen from model.
 const observedMasks=[{name:'HEND S50–90',hem:1,edge:50,ls:160,observed:6.6,uncertainty:.6},{name:'HEND S60–90',hem:1,edge:60,ls:166,observed:6.1,uncertainty:.6},{name:'NS S60–90',hem:1,edge:60,ls:165,observed:5.4},{name:'GRS S40–90',hem:1,edge:40,ls:142.5,observed:6.1}];
 function maskedAt(r,h,edge){let z=0;for(let i=0;i<36;i++){const g=bands[i];if((g.lat>0?0:1)!==h)continue;const lo=Math.min(Math.abs(g.lo),Math.abs(g.hi)),hi=Math.max(Math.abs(g.lo),Math.abs(g.hi)),share=hi<=edge?0:lo>=edge?1:(Math.sin(hi*rad)-Math.sin(edge*rad))/(Math.sin(hi*rad)-Math.sin(lo*rad));z+=A*g.w*share*r[6+4*i]/1e15;}return z;}
 const observedComparison=observedMasks.map(o=>{const r=rows.reduce((a,b)=>Math.abs(a[1]-o.ls)<Math.abs(b[1]-o.ls)?a:b),model=maskedAt(r,o.hem,o.edge);return{...o,modelLs:r[1],model,excess:model-o.observed,modelS50to60AtSameLs:o.hem===1?maskedAt(r,1,50)-maskedAt(r,1,60):null,modelSouth60AtSameLs:o.hem===1?maskedAt(r,1,60):null};});
 const inventoryResidual=data.map(r=>r.dryMbar+r.capTotal_E15kg*1e15*G/(100*A));
 const byHem=[north,south].map((h,i)=>({...h,perBandResidual:residual[i],maxMinusPerBandResidual:i?seasonalS:seasonalN}));
 const compareDaily={netAtmosphericMassSwing:press.winterSwing*KG/1e15,netBothCapsSwing:total.winterSwing,maxInventoryResidualMbar:Math.max(...inventoryResidual)-Math.min(...inventoryResidual)};
 return {sourceSHA,days:rows.length,units:'Mass in 10^15 kg except pressures mbar; exact series CSV rounded six decimals, arbitrary year origin is unchanged. min always same entire annual model series.',north:byHem[0],south:byHem[1],total,pressure:press,compareDaily,perBand,byMask,observedComparison};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url)console.log(JSON.stringify(mass(rowsFrom()),null,2));
