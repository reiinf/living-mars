import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';
import {trace,evaluate,forward,hgPhase,sidePhase,geometry} from './optics.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),q13=[process.env.Q13_SOLAR,path.resolve(here,'../../Q-13/solar'),path.resolve(here,'../mars-live-method/docs/research/Q-13/solar')].filter(Boolean).find(p=>fs.existsSync(path.join(p,'solar.mjs')));
if(!q13)throw Error('Provide Q13_SOLAR');
const {directionalSW}=await import(pathToFileURL(path.join(q13,'solar.mjs'))),src=JSON.parse(fs.readFileSync(path.join(here,'epf.json')));
const sum=a=>a.reduce((z,v)=>z+v,0),avg=a=>sum(a)/a.length,rmse=a=>Math.sqrt(avg(a.map(x=>x*x))),range=a=>a.length?[Math.min(...a),Math.max(...a)]:null;
const phases=[{id:'HG55',make:()=>hgPhase(.55)},{id:'HG65',make:()=>hgPhase(.65)},{id:'HG75',make:()=>hgPhase(.75)},{id:'sideLower12',make:()=>sidePhase({width:12})},{id:'sideLower24',make:()=>sidePhase({width:24})},{id:'sideLower40',make:()=>sidePhase({width:40})},{id:'sideUpper24',make:()=>sidePhase({width:24,upper:true})}];
const tauGrid=[0,.15,.3,.45,.6,.75,.9,1.05,1.2,1.5],As=Array.from({length:34},(_,i)=>(i+2)/100),omegas=[.90,.92,.94,.96];
const sceneViews=s=>s.observations.map(o=>({emission:o.emission,relativeAzimuth:s.relativeAzimuth}));
const residual=(v,s,indices)=>rmse(indices.map(i=>v.if[i]-s.observations[i].ifMeasured));
function fit(scene,phaseOptions,threshold=.006){
 const views=sceneViews(scene),indices=scene.observations.map((_,i)=>i),center=indices.find(i=>scene.observations[i].emission===0);
 const inner=scene.id==='OCK4088'?[1,2,3]:indices.filter(i=>Math.abs(scene.observations[i].emission)<=24);
 const outer=indices.filter(i=>!inner.includes(i));
 const candidates=[],matched=[],by={};
 for(const ph of phaseOptions)for(const tau of tauGrid){
 const p=ph.make(),cache=trace({tau,incidence:scene.incidence,views,phase:p,photons:30000,seed:2714});
 for(const A of As)for(const omega of omegas){
 const v=evaluate(cache,A,omega),r=residual(v,scene,inner),c=Math.abs(v.if[center]-scene.observations[center].ifMeasured);
 const q={phase:ph.id,g:p.g,tau,A,omega,innerRMSE:r,outerRMSE:residual(v,scene,outer),allRMSE:residual(v,scene,indices),centerAbsError:c,if:v.if,reflect:v.reflect,surfaceAbsorbed:v.surfaceAbsorbed,airAbsorbed:v.airAbsorbed,closure:v.residual};
 if(!by[ph.id]||r<by[ph.id].innerRMSE)by[ph.id]=q;
 if(c<=threshold)matched.push(q);if(r<=threshold)candidates.push(q);
 }}
 const best=Object.values(by).reduce((a,b)=>a.innerRMSE<=b.innerRMSE?a:b);
 const compact=a=>({count:a.length,reflect:range(a.map(x=>x.reflect)),surfaceA:range(a.map(x=>x.A)),tau:range(a.map(x=>x.tau)),omega:range(a.map(x=>x.omega)),surfaceAbsorbed:range(a.map(x=>x.surfaceAbsorbed)),airAbsorbed:range(a.map(x=>x.airAbsorbed)),outerRMSE:range(a.map(x=>x.outerRMSE))});
 const extremes=key=>[matched.reduce((a,b)=>a[key]<=b[key]?a:b),matched.reduce((a,b)=>a[key]>=b[key]?a:b)];
 return {id:scene.id,views:views.map(v=>geometry({incidence:scene.incidence,...v})),input:scene.observations,inner,outer,center,by,best,nearNadirEquivalent:compact(matched),multiAngleEquivalent:compact(candidates),examples:extremes('reflect'),atSameA:compact(matched.filter(v=>Math.abs(v.A-.10)<1e-10)),matchTolerance:threshold};
}
function verify(scene,model,photons=200000,seed=9314,shape=[0,0]){
 const ph=phases.find(x=>x.id===model.phase),p=ph.make(),cache=trace({tau:model.tau,incidence:scene.incidence,views:sceneViews(scene),phase:p,shape,photons,seed}),v=evaluate(cache,model.A,model.omega);
 return {photons,seed,shape,phase:model.phase,tau:model.tau,A:model.A,omega:model.omega,...v,rmse:residual(v,scene,scene.observations.map((_,i)=>i))};
}
const GX=[-.9602898564975363,-.7966664774136267,-.5255324099163290,-.1834346424956498,.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363],
 GW=[.1012285362903763,.2223810344533745,.3137066458778873,.3626837833783620,.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763];
function sphere(ph,tau,{photons=150000,seed=417,omega=.93,shape=[0,0]}={}){
 const A=[.16,.25],out=A.map(a=>({A:a,reflect:0,surfaceAbsorbed:0,airAbsorbed:0,Q13Reflect:0,Q13Surface:0,Q13Air:0})),rows=[];
 for(let i=0;i<GX.length;i++){
 const mu=(GX[i]+1)/2,w=GW[i]*mu,incidence=Math.acos(mu)*180/Math.PI,cache=trace({tau,incidence,views:[],phase:ph.make(),shape,photons,seed:seed+i});
 for(let j=0;j<A.length;j++){
 const a=A[j],m=evaluate(cache,a,omega),q=directionalSW({S:1,mu,albedo:a,layers:[{tauVis:tau,omega,g:.65}]});
 out[j].reflect+=w*m.reflect;out[j].surfaceAbsorbed+=w*m.surfaceAbsorbed;out[j].airAbsorbed+=w*m.airAbsorbed;
 out[j].Q13Reflect+=w*q.reflected;out[j].Q13Surface+=w*q.surfaceAbsorbed;out[j].Q13Air+=w*q.layerAbsorbed[0];
 rows.push({mu,A:a,w,deltaR:m.reflect-q.reflected,deltaS:m.surfaceAbsorbed-q.surfaceAbsorbed,deltaAir:m.airAbsorbed-q.layerAbsorbed[0],closure:m.residual});
 }}
 const F=586.2/4;
 return {phase:ph.id,tau,omega,seed,photons,shape,out:out.map(x=>({...x,deltaReflectedWm2:(x.reflect-x.Q13Reflect)*F,deltaSurfaceWm2:(x.surfaceAbsorbed-x.Q13Surface)*F,deltaAirWm2:(x.airAbsorbed-x.Q13Air)*F})),rows};
}
function surfaceTests(){
 const inc=47,views=[{emission:0,relativeAzimuth:120},{emission:52,relativeAzimuth:120},{emission:-52,relativeAzimuth:120}],out=[];
 for(const a of [.10,.25])for(const tau of [.3,.75])for(const shape of [[0,0],[.6,.25],[-.6,-.25]])for(const ph of [phases[1],phases[4]]){
 const v=forward({tau,incidence:inc,views,phase:ph.make(),shape,A:a,omega:.93,photons:120000,seed:647});
 out.push({tau,A:a,phase:ph.id,shape,...v});
 }
 const cloud=[];
 for(const tau of [.2,.5,.75])for(const A of [.1,.18,.25]){
 const p=sidePhase({ice:true,width:24}),v=forward({tau,incidence:inc,views,phase:p,A,omega:.98,photons:120000,seed:647});cloud.push({tau,A,phase:'conditional pure seasonal ice',...v});}
 return {sameHemisphericSurfaceA:out,iceControl:cloud};
}
function hemisphereCheck(){
 const n=16,azimuths=20,views=[],weights=[],nodes=[],incidence=47,tau=.5,A=.16,omega=.93,photons=200000,seed=946;
 // 16-point Gauss-Legendre quadrature transformed to 0<=mu<=1 and azimuth symmetry.
 for(let k=1;k<=n;k++){let x=Math.cos(Math.PI*(k-.25)/(n+.5)),dp;
  for(let iter=0;iter<20;iter++){let p=1,q=x;for(let i=2;i<=n;i++){let r=((2*i-1)*x*q-(i-1)*p)/i;p=q;q=r;}dp=n*(x*q-p)/(x*x-1);let dx=q/dp;x-=dx;if(Math.abs(dx)<1e-14)break;}
  let mu=(1+x)/2,w=1/((1-x*x)*dp*dp);nodes.push(mu);
  for(let j=0;j<azimuths;j++){views.push({emission:Math.acos(mu)*180/Math.PI,relativeAzimuth:(j+.5)*180/azimuths});weights.push(2*w*mu/azimuths);}
 }
 const m=forward({tau,incidence,views,A,omega,photons,seed,phase:hgPhase(.65)});
 return {tau,incidence,A,omega,photons,seed,directions:views.length,minimumMu:Math.min(...nodes),angularIntegral:sum(m.lambertEquivalent.map((v,i)=>v*weights[i])),escape:m.reflect,energyResidual:m.residual,truncated:m.truncated};
}
export function main(){
 const development=fit(src.scenes[0],phases),chosen=phases.find(x=>x.id===development.best.phase);
 // Prespecified HG .65 baseline and selected phase from development scene tested on different scene;
 // only inner views in each holdout scene estimate nuisance A/tau/SSA, never its outer views.
 const second=fit(src.scenes[1],[phases[1],chosen].filter((x,i,a)=>i===a.findIndex(y=>y.id===x.id)));
 const refined=[verify(src.scenes[0],development.best),verify(src.scenes[0],development.best,200000,577),verify(src.scenes[1],second.best),verify(src.scenes[1],second.best,200000,577)];
 const sphereRows=[.2,.5,.7].flatMap(tau=>[sphere(phases[1],tau),sphere(phases[4],tau),sphere(phases[6],tau)]);
 const numerical=[sphere(phases[1],.5,{seed:946,photons:300000})];
 return {scope:'conservative Monte Carlo plane-parallel 0.7um effective band; photons true directional and true hemisphere, conditional constant phase/SSA, not broadband Mars or new energy',criteria:'digits before runs; OCK4088 inner three angles fit, outer held out; choose phase on development; independent OCK4242 only |e|<=24 adjusts nuisance, >24 held out. outer RMSE<=.012 for narrow fit; physical flux closure. Side phase prior source Fig10 not fully independent from same EPF population; HG prior kept independently. Near-nadir equivalence tolerance .006 I/F; not statistical interval.',development,holdout:second,refined,sphere:sphereRows,numerical,surface:surfaceTests(),hemisphere:hemisphereCheck()};
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url)console.log(JSON.stringify(main(),null,2));
