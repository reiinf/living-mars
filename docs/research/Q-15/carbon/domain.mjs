import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {project,Q11,prepareGeometry,surfaceState,angularAlbedo} from './solver.mjs';
const {getCSV,bands,columns,priorSHA}=await import(pathToFileURL(path.join(project,'docs/research/Q-14/carbon/fixed.mjs')).href);
const {observedOptics}=await import(pathToFileURL(path.join(project,'docs/research/Q-12/carbon/observed-optics.mjs')).href);
const {geometry,sun}=Q11;
const here=path.dirname(fileURLToPath(import.meta.url));
export function domain(rows){
 const o=observedOptics(),total={n:0,W:0},conditions={
  muBelowPoint2:r=>r.mu<.2,muAbovePoint9:r=>r.mu>.9,muBelowPoint1:r=>r.mu<.1,muBelowPoint01:r=>r.mu<.01,
  tauBelowPoint2:r=>r.tau<.2,tauAbovePoint7:r=>r.tau>.7,tauAbove1point5:r=>r.tau>1.5,
  frostAffected:r=>r.f>0.1,ABelowPoint16:r=>r.Ad<.16||r.Af<.16,AAbovePoint25:r=>r.Ad>.25||r.Af>.25,
  Q14MCgrid:r=>r.mu>=.25&&r.tau>=.2&&r.tau<=.7&&r.Ad>=.16&&r.Ad<=.25&&r.Af>=.16&&r.Af<=.25,
  broadQ15Holdout:r=>r.mu>=.2&&r.mu<=.9&&r.tau<=1.5&&r.Ad>=.1&&r.Ad<=.65&&r.Af>=.1&&r.Af<=.65
 };
 const vals=Object.fromEntries(Object.keys(conditions).map(k=>[k,{n:0,W:0}]));
 const extrema=Object.fromEntries(['mu','tau','Ad','Af','f'].map(k=>[k,[Infinity,-Infinity]]));
 for(let day=1;day<rows.length;day++){
  const r=rows[day],prev=rows[day-1],s=geometry(day+.5,'modern'),I=sun(bands,day,'modern',1);
  for(let i=0;i<bands.length;i++){
   const b=bands[i],col={...columns[i],m:prev[3+4*i+3]},surf=surfaceState(b,col,r[1]),A=angularAlbedo(surf),dust=o.fn({ls:r[1],lat:b.lat}).dust;
   const rays=prepareGeometry(b,s.decl),norm=rays.reduce((z,x)=>z+x.mu*x.weight,0);
   if(norm===0){if(I.S[i]>1e-8)throw Error('sunlit polar night');continue;}
   for(const {mu,weight} of rays){
    const {albedoDirect:Ad,albedoDiffuse:Af}=A(mu),r={mu,tau:dust.vis,Ad,Af,f:surf.frostFraction},W=b.w*I.S[i]*mu*weight/norm;
    total.n++;total.W+=W;
    for(const k of Object.keys(extrema)){extrema[k][0]=Math.min(extrema[k][0],r[k]);extrema[k][1]=Math.max(extrema[k][1],r[k]);}
    for(const [k,fn] of Object.entries(conditions))if(fn(r)){vals[k].n++;vals[k].W+=W;}
   }
  }
 }
 return{sourceSHA:priorSHA,dayCount:rows.length-1,rayCount:total.n,incomingAreaTimeMeanWm2:total.W/(rows.length-1),extrema,coverage:Object.fromEntries(Object.entries(vals).map(([k,v])=>[k,{rays:v.n/total.n,insolation:v.W/total.W}])),note:'Exact Q13 daily geometry and frozen previous-state surface. These are condition prevalence, not validation results or extrapolation permission.'};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url)console.log(JSON.stringify(domain(getCSV()),null,2));
