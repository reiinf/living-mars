// Independent integrations for optional Q-08 artifacts. Throws if an explicitly named tree is absent.
import assert from 'node:assert/strict';import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';import {connect,brief,snapshotEvents} from './quantities.mjs';
const m=await connect(),nr=path.dirname(m.repo),here=path.dirname(fileURLToPath(import.meta.url));
function location(key,rel,local,needle){
 const pick=process.env[key]?[process.env[key]]:[...[].concat(rel).map(p=>path.resolve(here,p)),path.resolve(nr,local)];
 const found=pick.find(dir=>fs.existsSync(path.join(dir,needle)));if(!found)throw Error('Missing '+key+'; set it to the artifact checkout/directory');return path.resolve(found);
}
const imp=(dir,f)=>import(pathToFileURL(path.join(dir,f)).href),j=(dir,f)=>JSON.parse(fs.readFileSync(path.join(dir,f)));
const near=(x,y,t)=>assert(Math.abs(x-y)<=t,`${x} vs ${y} (±${t})`);
export async function observer(){
 const dir=location('MARS_UI_ROOT','../../../..','mars-surface-observer-candidate','src/surface-observer.js'),{createSurfaceHistory,crossings,patchGeometry}=await imp(dir,'src/surface-observer.js');
 const t=snapshotEvents(m).oneMgOutside.utcMs,results=[];
 for(let [age,at,open] of [[43.5,null,null],[64,t-1,false],[65,t,true],[67,m.clock.firstUtc(m.epoch+67*m.DAY),true]]){
  const u=at??m.clock.firstUtc(m.epoch+age*m.DAY),ms=m.clock.modelAtUtc(u),s=m.world.sample(ms),requests=[];
  const h=createSurfaceHistory({epoch:m.epoch,sample:v=>{assert(v>=m.epoch&&v<=ms);requests.push(v);return m.world.sample(v);}});
  const strip=structuredClone(s),fail=()=>{throw Error('Future-step ledger was read');};
  for(let col of strip.hydrology.sites)for(let k of ['energy','flows'])Object.defineProperty(col,k,{get:fail});Object.defineProperty(strip,'daily',{get:fail});
  const win=h(ms,strip,1,7),cross=crossings(win),shown=win.rows.at(-1).reading;
  if(open===false||open===null)assert.equal(cross,null);if(open===true){assert(cross<=ms);assert(m.world.sample(cross).hydrology.sites[1].diagnostics.exposedLiquidKgM2>=1e-6-1e-13);}
  for(let x of win.rows)assert(x.ms<=ms);assert.equal(shown.outside,m.world.sample(ms).hydrology.sites[1].diagnostics.exposedLiquidKgM2);
  const mismatch=h(ms,m.rawAge(89),1,7).rows.at(-1).reading;assert.deepEqual(mismatch,shown,'stale future frame');
  near(patchGeometry(shown.areaCm2).side**2,shown.areaCm2,1e-9);
  results.push({utc:new Date(u).toISOString(),areaCm2:shown.areaCm2,hasTrace:cross!==null,latestReadAge:(Math.max(...requests)-m.epoch)/m.DAY});
 }return results;
}
export async function transport(){
 const dir=location('MARS_BRINE_ROOT',['../transport','../brine'],'mars-next-brine','transport.mjs'),{runCellPair,G}=await imp(dir,'transport.mjs'),{getFrame,alternativeFrame}=await imp(dir,'run.mjs');
 const sum=(c,key)=>c.reduce((x,row)=>x+row[key],0),round=x=>Number(x.toPrecision(8));
 const audit=(frame,opts)=>{const r=runCellPair(frame,opts),total=c=>['bedIceKg','poreKg','skinIceKg','surfaceWaterKg','vaporKg'].reduce((a,k)=>a+sum(c,k),0),
   salt=c=>sum(c,'bedSaltKg')+sum(c,'surfaceSaltKg');for(const c of [r.initial,r.final]){near(total(c),24,1e-8);near(salt(c),.24,1e-10);assert(c.every(v=>v.surfaceSaltKg+1e-13>=v.dissolvedSurfaceSaltKg));}
  near(r.frictionHeatJ,G*r.geometry.dropM*(r.crossedWaterKg+r.crossedSaltKg),1e-8);assert(Math.abs(r.residual.energyJ)<1e-5);
  assert(r.crossedSaltKg<=(r.initial[0].surfaceSaltKg+1e-10));return {waterG:round(r.crossedWaterKg*1000),saltG:round(r.crossedSaltKg*1000),IRlostJ:round(r.irToSpaceJ)};};
 const f=getFrame(65),x=brief(m.rawAge(65),1,m);near(f.exposedKg,x.waterKgM2.open,1e-12);near(f.saltDissolved,.24,1e-12);
 const f7=alternativeFrame(),out=Object.fromEntries(Object.entries({selectedV6:[f,{}],sealed:[f,{labK:0}],level:[f,{slopeDeg:0}],fiveMMsill:[f,{sillM:.005}],changedLiquidusAt65:[f7,{}]}).map(([k,a])=>[k,audit(...a)]));
 assert(out.selectedV6.waterG>0);for(let n of ['sealed','level','fiveMMsill','changedLiquidusAt65'])assert.equal(out[n].waterG,0);
 return out;
}
export async function radiation(){
 const dir=location('MARS_RADIATION_ROOT','../radiation','mars-next-radiation','run.mjs'),{forcingOnly,predict,loadSets,study,linear}=await imp(dir,'run.mjs'),
 {historical,prospective,env}=loadSets(),report={};
 for(let [key,data] of Object.entries({historical,prospective})){
  assert(!data.holdout.some(s=>data.train.includes(s)));const f=forcingOnly(data,env,'figureMid'),fit=study(data,env);
  const bad=structuredClone(data);for(let k of data.holdout)for(let x of bad.sols[k].groundK.filter(Boolean))x[1]=999;
  assert.deepEqual(f,forcingOnly(bad,env,'figureMid'));const gamma=fit.fits.figureMid.trainFit.gamma,sols=predict(f,gamma).temps;
  let rms=[];for(const sol of data.holdout){const pts=data.sols[sol].groundK.filter(Boolean),errors=pts.map(([h,t])=>linear(sols[sol],h)-t);rms.push(Math.sqrt(errors.reduce((a,e)=>a+e*e,0)/errors.length));}
  const rmsMean=rms.reduce((a,x)=>a+x,0)/rms.length;near(rmsMean,fit.fits.figureMid.gates.meanRMSE_K,.0001);
  const P=study(bad,env);assert.equal(P.fits.figureMid.trainFit.gamma,gamma);assert.equal(fit.clearedForLive,false);
  report[key]={train:data.train,test:data.holdout,RMSE:rmsMean,grayRMSE:fit.fits.gray.gates.meanRMSE_K,persistenceMeanRMSE:fit.persistenceMeanRMSE_K,gates:fit.fits.figureMid.gates};
 }return report;
}
const checks={observer,transport,radiation};const chosen=process.argv.slice(2);
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 const answer={};for(const k of (chosen.length?chosen:Object.keys(checks))){if(!checks[k])throw Error('Unknown test '+k);answer[k]=await checks[k]();}
 console.log(JSON.stringify(answer,null,2));
}
