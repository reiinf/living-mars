import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {project,Q11,prepareDailySW,surfaceState,angularAlbedo} from './solver.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),q14=await import(pathToFileURL(path.join(project,'docs/research/Q-14/carbon/fixed.mjs')).href);
const {bands,columns,priorSHA}=q14,{observedOptics}=await import(pathToFileURL(path.join(project,'docs/research/Q-12/carbon/observed-optics.mjs')).href);
const sha=f=>createHash('sha256').update(fs.readFileSync(f)).digest('hex');
export const getRows=()=>q14.getCSV(process.env.Q13_CSV??[path.join(project,'docs/research/Q-13/carbon/spectral.csv'),path.join(here,'../mars-q13-carbon/spectral.csv')].find(x=>fs.existsSync(x)));
const fullBaseline=JSON.parse(fs.readFileSync(path.join(project,'docs/research/Q-14/carbon/attribution-sw.json'),'utf8')).results.baseline,{geometry,sun}=Q11;
function makeAccumulator(){return{n:0,W:[0,0,0,0,0],maxClosure:0,domainTotal:0,domainKnown:0};}
const unpack=q=>{const [incoming,R,S,L,U]=q.W.map(v=>v/q.n);return{days:q.n,incoming,reflected:R,ASR:incoming-R,surface:S,lower:L,upper:U,atmosphere:L+U,maxClosureWm2:q.maxClosure,independentProfileInsolationCoverage:q.domainTotal?q.domainKnown/q.domainTotal:null};};
export function fixedBudget(rows,cases,{stride=1}={}){
 if(!(Number.isInteger(stride)&&stride>=1))throw RangeError('stride');
 const names=Object.keys(cases),out=Object.fromEntries(names.map(k=>[k,{...makeAccumulator(),season:Array.from({length:4},makeAccumulator),lat:Array.from({length:bands.length},makeAccumulator),seasonLat:Array.from({length:4},()=>Array.from({length:bands.length},makeAccumulator)),minFraction:Infinity,maxFraction:-Infinity}]));
 const o=observedOptics(),samples=[];
 const add=(a,x,w,days,known,tot)=>{for(let n=0;n<5;n++)a.W[n]+=days*w*x[n];a.maxClosure=Math.max(a.maxClosure,Math.abs(x[0]-x[1]-x[2]-x[3]-x[4]));a.domainTotal+=days*w*tot;a.domainKnown+=days*w*known;};
 // Fixed predeclared consecutive blocks of actual chronological days and choose midpoint.
 // If a block crosses a season edge, split it deterministically at that edge.
 for(let start=1;start<rows.length;){
  const q=Math.floor(rows[start][1]/90);let end=Math.min(start+stride,rows.length);
  for(let j=start+1;j<end;j++)if(Math.floor(rows[j][1]/90)!==q){end=j;break;}
  const j=start+Math.floor((end-start-1)/2),d=end-start,r=rows[j],p0=rows[j-1],orb=geometry(j+.5,'modern'),inc=sun(bands,j,'modern',1),ls=r[1],season=Math.floor(ls/90);
  samples.push({day:j+1,ls,representedDays:d});
  for(let i=0;i<bands.length;i++){
   const g=bands[i],col={...columns[i],m:p0[3+4*i+3]},surf=surfaceState(g,col,ls),A=angularAlbedo(surf),dust=o.fn({ls,lat:g.lat,pMbar:p0[2]*g.pFactor,midDay:j+.5}).dust;
   for(const k of names){
    const c=cases[k],candidate=c.profile?.({ls,lat:g.lat,pMbar:p0[2]*g.pFactor,CO2iceKgM2:col.m});
    // An explicitly absent profile is represented by exact old weights, never a measured value.
    const known=c.profile&&candidate!==null&&candidate!==undefined&&candidate.weights!==null&&candidate.weights!==undefined,
          weights=known?candidate.weights:dust.weights;
    if(!Array.isArray(weights)||weights.length!==2||weights.some(v=>!Number.isFinite(v)||v<0)||Math.abs(weights[0]+weights[1]-1)>1e-10)throw Error('profile mass/optical weight');
    const layers=weights.map(w=>({tauVis:dust.vis*w,omega:dust.ssa,g:dust.g}));
    const params={band:g,declinationRad:orb.decl,Snormal:orb.S,layers,normalizeTo:inc.S[i]};
    const s=(c.prepare??prepareDailySW)(params)(A),x=[s.incoming,s.reflected,s.surfaceAbsorbed,...s.layerAbsorbed];
    if(x.length!==5||x.some(v=>!Number.isFinite(v)||v< -1e-10))throw Error('invalid transfer output');
    if(Math.abs(x[0]-inc.S[i])>1e-8||Math.abs(x[0]-x[1]-x[2]-x[3]-x[4])>1e-8)throw Error('nonclosing solar');
    const b=out[k],z=b.season[season],lat=b.lat[i],sqlat=b.seasonLat[season][i],flag=c.profile?x[0]:0,measured=known?x[0]:0;
    for(const [a,w] of [[b,g.w],[z,g.w],[lat,1],[sqlat,1]])add(a,x,w,d,measured,flag);
    if(x[0]>0){b.minFraction=Math.min(b.minFraction,...x.slice(1).map(v=>v/x[0]));b.maxFraction=Math.max(b.maxFraction,...x.slice(1).map(v=>v/x[0]));}
   }
  }
  for(const k of names){const b=out[k],z=b.season[season];b.n+=d;z.n+=d;for(const p of b.lat)p.n+=d;for(const p of b.seasonLat[season])p.n+=d;}
  start=end;
 }
 return{
  sourceSHA:priorSHA,method:'Q13 spectral frozen last-year rounded daily states; previous surface mass/optics, actual solar quadrature; same optical total, no source changes or mass/temperature update; chronological equal-length blocks weighed by exact elapsed days and split at Ls quadrant boundary',
  stride,samples,fullOldReference:{incoming:fullBaseline.incoming,reflected:fullBaseline.reflected,ASR:fullBaseline.ASR,surface:fullBaseline.surfaceAbsorbed,lower:fullBaseline.lowerAbsorbed,upper:fullBaseline.upperAbsorbed},
  results:Object.fromEntries(names.map(k=>{const a=out[k];return[k,{...unpack(a),minFraction:a.minFraction,maxFraction:a.maxFraction,seasons:a.season.map(unpack),latitude:a.lat.map((x,i)=>({lat:bands[i].lat,...unpack(x)})),seasonLat:a.seasonLat.map(aa=>aa.map((x,i)=>({lat:bands[i].lat,...unpack(x)})))}];}))
 };
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const stride=Number(process.argv[2]??7);console.log(JSON.stringify(fixedBudget(getRows(),{old:{}},{stride}),null,2));
}
