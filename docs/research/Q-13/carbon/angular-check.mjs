
import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';import {gunzipSync} from 'node:zlib';
import {project,Q11,init3} from './solver.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),find=(a,b)=>[path.resolve(here,a),path.resolve(here,b)].find(p=>fs.existsSync(p));
const {dailySW,prepareDailySW}=await import(pathToFileURL(find('../solar/solar.mjs','../mars-q13-solar/solar.mjs')).href);
const {angularAlbedo}=await import(pathToFileURL(find('../solar/surface.mjs','../mars-q13-solar/surface.mjs')).href);
const {radiativeColumn}=await import(pathToFileURL(path.join(project,'docs/research/Q-12/energy/column.mjs')).href),{slabSW}=await import(pathToFileURL(path.join(project,'docs/research/Q-12/dust/dust.mjs')).href);
const {observedOptics}=await import(pathToFileURL(path.join(project,'docs/research/Q-12/carbon/observed-optics.mjs')).href);
const {mesh,geometry,sun}=Q11,mola=fs.readFileSync(path.join(project,'assets/mola-height.bin')),bands=mesh(mola,36);
export function angularCheck(csv){
 const rows=csv.trim().split(/\r?\n/).slice(1).map(l=>l.split(',').map(Number)),o=observedOptics(),acc=[0,0,0],split=Array.from({length:3},()=>[0,0,0]),season=Array.from({length:4},()=>({n:0,plain:0,angular:0,incoming:0}));
 let maxChange=0;
 for(let j=0;j<rows.length;j++){
  const r=rows[j],prev=rows[(j+rows.length-1)%rows.length],orb=geometry(j+.5,'modern'),inc=sun(bands,j,'modern',1);let P=0,A=0,I=0;
  for(let i=0;i<36;i++){const b=bands[i],m=prev[3+4*i+3],f=m/(1+m),pol=Math.abs(b.lat)>=50,n=b.lat>0,bare=pol?(n?.2:.3):.23,frost=n?.39:.51,albedo=(1-f)*bare+f*frost;
   const d=o.fn({ls:r[1],lat:b.lat,pMbar:r[2]*b.pFactor}).dust,layers=[0,1].map(k=>({tauVis:d.vis*d.weights[k],omega:d.ssa,g:d.g}));
   const params={band:b,declinationRad:orb.decl,Snormal:orb.S,layers,normalizeTo:inc.S[i]},calc=prepareDailySW?prepareDailySW(params):(a=>dailySW({...params,albedo:a}));
   const x=calc(albedo),y=calc(angularAlbedo({bareAlbedo:bare,frostAlbedo:frost,frostFraction:f}));
   const old=radiativeColumn(0,[0,0],inc.S[i],0,{dust:d,weights:[.5,.5],albedo,epsSurface:.96,gasGain:1,slabSW,mu:.5});
   for(const [k,v] of [[0,[old.absorbedSWsurface,...old.absorbedSWlayers]],[1,[x.surfaceAbsorbed,...x.layerAbsorbed]],[2,[y.surfaceAbsorbed,...y.layerAbsorbed]]])for(let n=0;n<3;n++)split[k][n]+=b.w*v[n];
   P+=b.w*x.reflected;A+=b.w*y.reflected;I+=b.w*x.incoming;maxChange=Math.max(maxChange,Math.abs(y.reflected-x.reflected));
  }
  const q=season[Math.floor(r[1]/90)];q.n++;q.plain+=P;q.angular+=A;q.incoming+=I;acc[0]+=P;acc[1]+=A;acc[2]+=I;
 }
 return {method:'Frozen direction-only surface frost state, previous-step optics; no temperature or mass update; actual measured-informed angular curve applies bare only, conditional reference A45',plainReflected:acc[0]/rows.length,angularReflected:acc[1]/rows.length,incoming:acc[2]/rows.length,deltaReflected:(acc[1]-acc[0])/rows.length,splitAbsorbedWm2:{fixedMu:split[0].map(x=>x/rows.length),directZenith:split[1].map(x=>x/rows.length),angularSurface:split[2].map(x=>x/rows.length),order:['surface','lowerAtmos','upperAtmos']},maxBandDailyDelta:maxChange,season:season.map(q=>({plain:q.plain/q.n,angular:q.angular/q.n,delta:(q.angular-q.plain)/q.n,incoming:q.incoming/q.n}))};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){const file=process.argv[2]??path.join(here,'directional.csv'),raw=fs.readFileSync(file);console.log(JSON.stringify(angularCheck(file.endsWith('.gz')?gunzipSync(raw).toString():raw.toString()),null,2));}

