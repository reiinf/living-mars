/** Independent inert-rock lower-boundary sensitivity. No new water, gas, event, or heat source.
 * Attaches a hermetically dry conductor BELOW the exact original finite volatile slab.
 * The upper candidate is unmodified apart from its supported signed f.bottomW hook.
 * Model days are 86400 s; deepest seasonal boundary = N e-folding depths from the surface.
 */
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import assert from 'node:assert/strict';import {MY,harmonicSlab} from './physics.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),mod=[process.env.MARS_COLUMN_MODULE,path.resolve(here,'../mars-daily-multilayer/column.mjs'),path.resolve(here,'../multilayer/column.mjs')].find(x=>x&&fs.existsSync(x));
const {grid,initial,step,mass,energy,surfaceK,ledger,workspace,check,K}=await import(pathToFileURL(mod).href);
const {reference,forced,REV}=await import(pathToFileURL(path.resolve(path.dirname(mod),'replay.mjs')).href);
const sum=x=>x.reduce((s,n)=>s+n,0),near=(a,b,t,cap)=>assert(Math.abs(a-b)<=t,cap+' '+a+' '+b);
export function backing(g,initialK,depthSkin=4,refine=1,dt=450){
 const delta=Math.sqrt(g.p.alpha*MY/Math.PI),base=depthSkin*delta,span=base-g.D;if(!(span>0&&refine>=1))throw RangeError('backing geometry');
 const maxDz=.10/refine,n=Math.ceil(span/maxDz),dx=span/n,cap=g.cv*dx,ci=cap/dt,faceG=g.k/dx,topG=2*g.k/(dx+g.dx.at(-1)),a=new Float64Array(n),fwd=new Float64Array(n),rhs=new Float64Array(n),x=new Float64Array(n);
 for(let i=0;i<n;i++){const gl=i?faceG:topG,gr=i+1<n?faceG:0,aa=ci+gl+gr;a[i]=1/(aa-(i?(-gl)*fwd[i-1]:0));fwd[i]=-gr*a[i];}
 let E=0,Qnet=0,maxResidual=0,maxCumulative=0,maxBaseChange=0;
 function advance(wetBottomK){const old=E;
  for(let i=0;i<n;i++){let b=ci*x[i];if(i===0)b+=topG*(wetBottomK-initialK);rhs[i]=(b+(i?faceG*rhs[i-1]:0))*a[i];}
  for(let i=n-1;i>=0;i--)x[i]=rhs[i]-(i+1<n?fwd[i]*x[i+1]:0);
  const qToWet=topG*(x[0]-(wetBottomK-initialK));E=cap*sum(x);Qnet-=qToWet*dt;maxResidual=Math.max(maxResidual,Math.abs((E-old)+qToWet*dt));maxCumulative=Math.max(maxCumulative,Math.abs(E-Qnet));maxBaseChange=Math.max(maxBaseChange,Math.abs(x[n-1]));
  return qToWet;
 }
 return {advance,read:()=>({dryLayers:n,dryDepthStartM:g.D,dryDepthEndM:base,dryDxM:dx,deltaM:delta,addedCapacityJPerK:n*cap,waterKg:0,dryGasMol:0,saltKg:0,initialK,initialGradientK:0,netEnergyRelToInitialJ:E,netEnergyFromWetJ:Qnet,maxStepResidualJ:maxResidual,maxCumResidualJ:maxCumulative,maxTemperatureChangeAtFarBottomK:maxBaseChange,topK:initialK+x[0],baseK:initialK+x[n-1]})};
}
const deltaEnd=(x,y)=>(typeof x==='number'&&typeof y==='number')?x-y:null;
let count=0;
export function runBacking({id='hellas',end=2272,dt=450,depthSkin=4,lowerRefine=1,upperRefine=1,ref=null}={}){
 ref=ref??reference(id,end);
 const g=grid(ref.site,{refine:upperRefine}),Ti=ref.frames[0].T,s=initial(g,Ti),rocks=depthSkin?backing(g,Ti,depthSkin,lowerRefine,dt):null,w=workspace(g);assert.equal(Number.isInteger(86400/dt),true);
 const H0=energy(s),M0=mass(s),salt0=sum(g.salt),acc=ledger(g),st={extJ:0,signedFromDeepJ:0,grossUpJ:0,grossDownJ:0,maxStepResidualJ:0,maxWholeResidualJ:0,maxWaterErrorKg:0};
 const ranges=[[0,end],[0,Math.min(end,1)],[0,Math.min(end,30)],[44,45],[57,58],[0,160],[0,687],[685,687],[1585,2272]].filter(([a,b])=>b>a&&b<=end);
 const win=Object.fromEntries(ranges.map(([a,b])=>[a+'-'+b,{begin:a,end:b,liquidHours:0,maxLiquidKg:0,minSkinK:Infinity,maxSkinK:-Infinity,baseSensibleUpJ:0,baseSensibleDownJ:0,firstTraceAge:null,meanBottomK:0}]));
 const obs={},want=new Set([1,30,44,45,57,58,65,68,160,687,1585,end]),ageObs=57.116338541666664,stepObs=Math.floor(ageObs*86400/dt);
 for(let z=0,N=end*86400/dt;z<N;z++){
   const t=z*dt,f=forced(ref,g,t+dt/2),Eg=energy(s),q=rocks?rocks.advance(s.T[g.n-1]):0;f.bottomW=q;
   const b=ledger(g);step(g,s,f,dt,b,w);check(s,g);const H=energy(s),M=mass(s),age=(t+dt)/86400;
   const ext=b.swAbsJ+b.lwAbsDownJ-b.lwUpJ+b.sensibleJ;near(b.bottomJ,q*dt,.00001,'paired lower-boundary heat');
   st.maxStepResidualJ=Math.max(st.maxStepResidualJ,Math.abs((H-Eg)-(ext+b.bottomJ)));
   st.extJ+=ext;st.signedFromDeepJ+=b.bottomJ;st.grossUpJ+=Math.max(0,b.bottomJ);st.grossDownJ-=Math.min(0,b.bottomJ);
   st.maxWaterErrorKg=Math.max(st.maxWaterErrorKg,Math.abs(M-M0));const a=rocks?.read();st.maxWholeResidualJ=Math.max(st.maxWholeResidualJ,Math.abs((H-H0)+(a?.netEnergyRelToInitialJ??0)-st.extJ));
   const L=sum(s.l),sk=surfaceK(g,s,f);
   for(const r of Object.values(win)){if(t<r.begin*86400||t>=r.end*86400)continue;r.liquidHours+=L>=1e-6?dt/3600:0;r.maxLiquidKg=Math.max(r.maxLiquidKg,L);if(L>=1e-6)r.firstTraceAge??=age;r.minSkinK=Math.min(r.minSkinK,sk);r.maxSkinK=Math.max(r.maxSkinK,sk);r.baseSensibleUpJ+=Math.max(0,b.bottomJ);r.baseSensibleDownJ-=Math.min(0,b.bottomJ);r.meanBottomK+=s.T[g.n-1]*dt/((r.end-r.begin)*86400);}
   if(want.has(age)||z+1===stepObs){obs[age]={atModelAge:age,liquidKg:L,iceKg:sum(s.m)-L,vaporKg:sum(s.v),skinK:surfaceK(g,s,forced(ref,g,t+dt)),wetBottomK:s.T[g.n-1],rockTopK:a?.topK??null,rockBottomK:a?.baseK??null};}
 }
 const rs=rocks?.read()??null;
 assert(st.maxWaterErrorKg<1e-8&&sum(g.salt)===salt0&&st.maxStepResidualJ<1e-5&&st.maxWholeResidualJ<.01);
 if(rs){assert(rs.maxStepResidualJ<1e-5&&rs.maxCumResidualJ<.01);near(rs.netEnergyFromWetJ,-st.signedFromDeepJ,.001,'net interface');}
 return {id,end,dt,depthSkin,lowerRefine,upperRefine,upperGeometry:{depthM:g.D,n:g.n,C:sum(g.C),salt:salt0,openingWaterKg:M0,TinitialK:Ti,dryMoles:g.site.dryMoles},windows:win,observations:obs,ledger:st,backing:rs};
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 const args=process.argv.slice(2),short=args.includes('--short'),hours=args.includes('--quick'),end=hours?60:short?687:2272;
 const list=args.includes('--extended')?[[0,450,1],[4,450,1],[8,450,1],[4,225,2]]: [[0,450,1],[4,450,1],[8,450,1]];const ref=reference('hellas',end),cases=[];
 for(const [d,dt,n] of list)cases.push(runBacking({ref,end,dt,depthSkin:d,lowerRefine:n}));
 console.log(JSON.stringify({referenceRevision:REV,scope:'Laboratory lower thermal boundary only. No volatile, source, mass transfer, weather adjustment or extra imposed heat.',cases},null,2));
}
