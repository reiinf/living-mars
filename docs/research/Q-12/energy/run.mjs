// Portable Q12 pressure-resolved dry-control benchmark; not the coupled carbon engine/site.
import fs from 'node:fs';import {pathToFileURL,fileURLToPath} from 'node:url';import path from 'node:path';
import {columnGeometry,radiativeColumn,convectiveAdjustment,dryGain,SIGMA} from './column.mjs';
const here=path.dirname(fileURLToPath(import.meta.url));
const relativeQ11=path.resolve(here,'../../Q-11/energy'),localQ11=path.resolve(here,'../mars-live-q11/docs/research/Q-11/energy');
const q11base=[process.env.Q11_ENERGY,relativeQ11,localQ11].filter(Boolean).find(p=>fs.existsSync(path.join(p,'thermal.mjs')));
if(!q11base)throw Error('Provide Q11_ENERGY: directory of Q11 energy research');
const Q11=await import(pathToFileURL(path.join(q11base,'thermal.mjs'))),tes=JSON.parse(fs.readFileSync(path.join(q11base,'modern-control.json'),'utf8'));
const dustBase=[path.resolve(here,'../dust'),path.resolve(here,'../mars-q12-dust')].find(p=>fs.existsSync(path.join(p,'dust.mjs')));
if(!dustBase)throw Error('Provide sibling dust research module');
const {slabSW}=await import(pathToFileURL(path.join(dustBase,'dust.mjs')));
const observed=JSON.parse(fs.readFileSync(path.join(here,'mcs-profiles.json'),'utf8'));
const {makeGrid,mean,dailySolar,orbit,dryDiffusion,transport,DAY,YEAR}=Q11;
const sum=a=>a.reduce((z,v)=>z+v,0),avg=a=>sum(a)/a.length,rmse=a=>Math.sqrt(avg(a.map(v=>v*v)));
const weighted=(bands,vals)=>bands.reduce((z,b,i)=>z+b.w*vals[i],0);
const dot=(a,b)=>a.reduce((z,x,i)=>z+x*b[i],0);
export function coefficients(n,pCO2,{dust,cloud,legacyAirFraction,gasGain,weights,epsSurface=.98,albedo=.25,mu=.5,outside='flat'}={}){
 const z=Array(n).fill(0),Tunit=(1/SIGMA)**.25,opts={epsSurface,albedo,weights,gasGain,mu,outside,dust,cloud,slabSW};
 if(gasGain===undefined)delete opts.gasGain;
 const sw=radiativeColumn(0,z,1,pCO2,opts),matrix=[],em=[];
 for(let j=0;j<=n;j++){let v=Array(n+1).fill(0);v[j]=Tunit;let col=radiativeColumn(v[0],v.slice(1),0,pCO2,opts);matrix.push([col.surfaceNet,...col.layerNet]);em.push(col.olr);}
 const rw=legacyAirFraction==null?[sw.absorbedSWsurface,...sw.absorbedSWlayers]:[(1-albedo)*(1-legacyAirFraction),...Array.from({length:n},(_,i)=>(1-albedo)*legacyAirFraction*(weights?.[i]??1/n))];
 return {matrix:Array.from({length:n+1},(_,i)=>matrix.map(v=>v[i])),em,sw:rw,asr:sum(rw)};
}
function interp(bands,v,lat){const i=bands.findIndex(b=>b.lat>=lat);if(i<=0)return i===0?v[0]:v.at(-1);const t=(lat-bands[i-1].lat)/(bands[i].lat-bands[i-1].lat);return v[i-1]*(1-t)+v[i]*t;}
function frozenSeasonGrid(b,N){return Array.from({length:N},(_,d)=>{const orb=orbit((d+.5)*YEAR/N);return {...orb,solar:dailySolar(b,orb.ls,orb.swNormal)};});}
const choice=ls=>Math.floor(ls/90);
export function simulate(n,{p=6.36,pc=p*(6.0738/6.36),Dref=.015,exponent=1,legacyAirFraction=.08,dust,cloud,albedo=.25,epsSurface=.98,gamma=250,cycles=4,bandsN=24,sub=12,outside='flat',conv=true}={}){
 const b=makeGrid(bandsN),N=687,dt=YEAR*DAY/(N*sub),grid=frozenSeasonGrid(b,N),geom=columnGeometry(p,n),Cs=gamma*Math.sqrt(YEAR*DAY/Math.PI),C=[Cs,...geom.map(g=>g.capacityJm2K)],op=coefficients(n,pc,{legacyAirFraction,dust,cloud,albedo,epsSurface,outside}),D=dryDiffusion(p,{Dref,exponent}),H=.09*p/6.36;
 // Atmosphere alone advects dry sensible heat, proportional to its layer mass.
 let T=b.map(()=>[210,...Array(n).fill(180)]),stored=0,globalBudget=0,maxLocalResidual=0,adjusts=0,adjError=0,minK=1e9,maxK=0;
 const seas=Array.from({length:4},()=>({n:0,olr:Array(b.length).fill(0),T:b.map(()=>Array(n+1).fill(0))}));
 const snaps=[];
 for(let y=0;y<cycles;y++)for(let d=0;d<N;d++){
 const {ls,solar}=grid[d],q=choice(ls);let dayOLR=Array(b.length).fill(0),dayT=b.map(()=>Array(n+1).fill(0));
 for(let step=0;step<sub;step++){
  let Qlayer=Array.from({length:n},(_,k)=>transport(b,T.map(x=>x[k+1]),p,{Dref:Dref*geom[k].fraction,exponent}).source);
  let emitted=0,ASR=0,store=0;
  T=T.map((row,i)=>{
  const em=row.map(v=>SIGMA*v**4),olr=dot(op.em,em),sourceH=H*(row[0]-row[1]),rate=op.matrix.map((v,k)=>dot(v,em)+op.sw[k]*solar[i]+(k>0?Qlayer[k-1][i]:0)+(k===0?-sourceH:k===1?sourceH:0));
  const balance=op.asr*solar[i]-olr+sum(Qlayer.map(a=>a[i]));maxLocalResidual=Math.max(maxLocalResidual,Math.abs(sum(rate)-balance));
  const next=row.map((v,k)=>v+rate[k]*dt/C[k]);if(next.some(v=>!Number.isFinite(v)||v<20||v>400))throw Error('out of thermal bounds, refine dt');
  let adjusted={T:next.slice(1),deltaJm2:0,adjustedLayers:0};
  if(conv)adjusted=convectiveAdjustment(next.slice(1),geom);
  adjError=Math.max(adjError,Math.abs(adjusted.deltaJm2));adjusts+=adjusted.adjustedLayers;
  const fixed=[next[0],...adjusted.T];emitted+=b[i].w*olr;ASR+=b[i].w*op.asr*solar[i];store+=b[i].w*sum(row.map((v,k)=>(fixed[k]-v)*C[k]));
  if(y===cycles-1){dayOLR[i]+=olr/sub;for(let k=0;k<=n;k++){dayT[i][k]+=fixed[k]/sub;minK=Math.min(minK,fixed[k]);maxK=Math.max(maxK,fixed[k]);}}
  return fixed;});
  if(y===cycles-1){globalBudget+=(ASR-emitted)*dt;stored+=store;}
 }
 if(y!==cycles-1)continue;
 const s=seas[q];s.n++;s.olr=s.olr.map((v,i)=>v+dayOLR[i]);s.T=s.T.map((row,i)=>row.map((v,k)=>v+dayT[i][k]));snaps.push({ls,T:dayT});
 }
 for(const s of seas){s.olr=s.olr.map(v=>v/s.n);s.T=s.T.map(row=>row.map(v=>v/s.n));}
 const phaseAt=ls=>{const sel=snaps.filter(s=>Math.abs(((s.ls-ls+540)%360)-180)<=2.5);if(!sel.length)throw Error('time coverage');return b.map((_,i)=>Array.from({length:n+1},(_,k)=>avg(sel.map(s=>s.T[i][k]))));};
 const byPhase=new Map([45,135,225,315].map(ls=>[ls,phaseAt(ls)]));
 const rows=observed.map(o=>{
  // All requested pressures inside this conditional global reference column, no extrapolated atmosphere.
  const k=geom.findIndex(z=>o.pPa<=z.lowerMbar*100&&o.pPa>=z.upperMbar*100);
  if(k<0)return null;
  const predicted=interp(b,byPhase.get(o.ls).map(row=>row[k+1]),o.lat);
  return {...o,modelK:predicted,errorK:predicted-o.mean2LT,layer:k};
 }).filter(Boolean);
 const mcsTrain=rmse(rows.filter(r=>r.ls<180).map(r=>r.errorK)),mcsHold=rmse(rows.filter(r=>r.ls>=180).map(r=>r.errorK));
 const olrRows=tes.rows.map(row=>({lat:row[0],observed:row.slice(1,5),pred:seas.map(s=>interp(b,s.olr,row[0]))}));
 const olrHold=rmse(olrRows.flatMap(o=>o.pred.slice(2).map((v,i)=>v-o.observed[i+2]))),seasOLR=seas.map(s=>weighted(b,s.olr)),annOLR=sum(seas.map((s,i)=>s.n*seasOLR[i]))/sum(seas.map(s=>s.n));
 const annualTemps=Array.from({length:n+1},(_,k)=>sum(seas.map(s=>s.n*weighted(b,s.T.map(v=>v[k]))))/N);
 const subset=rows.filter(x=>x.ls>=180&&x.pPa<=180),upperRMSE=rmse(subset.map(x=>x.errorK));
 return {n,p,pc,D,H,epsSurface,gamma,albedo,legacyAirFraction:legacyAirFraction??null,dust:dust??null,cloud:cloud??null,cycles,sub,bandsN,conv,geometry:geom,annualTemps,annOLR,seasOLR,olrHold:p===6.36?olrHold:null,mcsTrain:p===6.36?mcsTrain:null,mcsHold:p===6.36?mcsHold:null,upperRMSE:p===6.36?upperRMSE:null,mcsSamples:p===6.36?rows.length:0,minK,maxK,closureJm2:stored-globalBudget,maxLocalResidualWm2:maxLocalResidual,convectiveAdjustmentCount:adjusts,convectiveResidualJm2:adjError,pass:p===6.36?mcsHold<=10&&olrHold<=10&&Math.abs(annOLR-111.7)<=2.4&&seasOLR.every((v,i)=>Math.abs(v-tes.globalSeason[i])<=tes.globalSeasonSE[i]):null,rows:p===6.36?rows:[]};
}
export function main(){const dust={vis:.5,ir:.5/2.6,ssa:.93,g:.65},cloud={vis:.1,ir:.018,ssa:.98,g:.8,weights:[0,0,.7,.3]};
 const same=Array.from([1,2,4,8],n=>({label:'Q11-like same-SW partition',...simulate(n)}));
 const aerosol1=simulate(4,{legacyAirFraction:null,dust}),aerosol2=simulate(8,{legacyAirFraction:null,dust});
 const withoutCloud=simulate(4,{legacyAirFraction:null,dust}),withCloud=simulate(4,{legacyAirFraction:null,dust,cloud});
 const refined=simulate(4,{legacyAirFraction:null,dust,sub:24});
 const thick=simulate(4,{p:198,pc:176,legacyAirFraction:null,dust});
 return {scope:'one dry EBM surface + equal-mass atmospheric layers with declared aerosol columns, fixed modern 6.36 mbar / isolated thick 198 mbar control; no CO₂ frost, topographic pressure, real dust climatology or geology input',gate:'mcs heldout <=10 K; TES heldout <=10 W/m2; annual and all seasons within quoted error; no tuning',same,aerosol:[aerosol1,aerosol2],cloud:[withoutCloud,withCloud],refined,thick};}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url)console.log(JSON.stringify(main(),null,2));
