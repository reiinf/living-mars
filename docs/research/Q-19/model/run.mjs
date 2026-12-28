import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';import {gzipSync,gunzipSync} from 'node:zlib';import {fileURLToPath,pathToFileURL} from 'node:url';
import {cases as bank} from './bank.mjs';import {init,step,partial,psIce,psLiquid,SOL,Hads,enth} from './physics.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),sum=a=>a.reduce((s,x)=>s+x,0),sha=x=>createHash('sha256').update(x).digest('hex'),fin=x=>typeof x==='number'&&Number.isFinite(x),round=(x,d=9)=>fin(x)?Math.round(x*10**d)/10**d:null;
const validHum=r=>r.humidityValid===true&&fin(r.pH2OPa)&&r.pH2OPa>0&&r.pH2OPa<10;
const validAir=r=>fin(r.tAirK)&&r.tAirK>=110&&r.tAirK<=332&&fin(r.pPa)&&r.pPa>50&&r.pPa<2000&&(r.airForcingValid!==false);
const actualGround=r=>fin(r.tSurfaceK)&&r.tSurfaceK>=110&&r.tSurfaceK<=332&&r.forcingValid!==false;
function timeGap(r){
 const h=r.support?.pH2OPa,m=r.metSupportHours;if(!h||!Array.isArray(m))return null;
 return 60*Math.max(0,m[0]-h.lastLTST,h.firstLTST-m[1]);
}
export function normalize(rawArrays){
 const rows=rawArrays.flat().map((r,i)=>{
  if(!fin(r.sol)||!fin(r.ltstHour)||r.ltstHour<0||r.ltstHour>=24||!fin(r.elapsedSec)||!r.site||!r.split)throw Error('observation geometry invalid');
  const ok=validAir(r),ground=ok&&actualGround(r),type=ok?(ground?'measured-skin':'air-as-skin-proxy'):null,uid=[r.site,r.sol,r.bin??r.ltstHour].join('/');
  return{uid,id:i,row:r,type,strict:ground&&r.forcingStrict===true,hum:validHum(r),timeGapMin:timeGap(r)};
 }).sort((a,b)=>a.row.site.localeCompare(b.row.site)||a.row.elapsedSec-b.row.elapsedSec);
 if(new Set(rows.map(r=>r.uid)).size!==rows.length)throw Error('duplicate observation rows');
 return rows;
}
export function segments(rows){
 const out=[];let cur=null,last=null;
 for(const z of rows){
  const r=z.row, gap=last?r.elapsedSec-last.row.elapsedSec:Infinity;
  // Actual contiguous intervals; split at site/split or at transition between observed and proxy surface temperature.
  const append=z.type&&cur&&last.type===z.type&&r.site===last.row.site&&r.split===last.row.split&&gap>0&&gap<=1.51*(r.binMinutes??20)/1440*SOL;
  if(!append){if(cur)out.push(cur);cur=z.type?{type:z.type,site:r.site,split:r.split,rows:[]}:null;}
  if(cur&&z.type)cur.rows.push(z);last=z;
 }
 if(cur)out.push(cur);
 return out.map((s,i)=>({...s,id:i,startIndex:s.rows.findIndex(v=>v.hum)})).filter(s=>s.startIndex>=0&&s.rows.length>s.startIndex+1).map(s=>({...s,rows:s.rows.slice(s.startIndex)}));
}
function met(z,opt){const r=z.row;return{P:r.pPa,air:r.tAirK,skin:(z.type==='measured-skin'?r.tSurfaceK:r.tAirK)+opt.groundShift,wind:fin(r.windMS)?r.windMS:null};}
function interp(a,b,u){return{P:a.P+(b.P-a.P)*u,air:a.air+(b.air-a.air)*u,skin:a.skin+(b.skin-a.skin)*u,wind:fin(a.wind)&&fin(b.wind)?a.wind+(b.wind-a.wind)*u:null};}
const snap=s=>({W:s.W,B:s.B,S:s.S,F:s.F,D:s.D,Db:s.Db,H:enth(s)});
const energyKeys=['latentF','latentS','sensibleFixed','sensPhase','dH','signedExternalHeat','workVdPwater','workVdPDry','workByGasWater'];
const grossKeys=['condF','sublF','ads','des','BtoA','AtoB'];
function accum(){
 return{steps:0,maxMass:0,maxStepEnergy:0,maxColumnRatio:0,domain:{normalizedCap:0,iceLimit:0,outsidePhoenixP:0,pressureGuard:0,windFallback:0,columnExceed:0,saturated:0,iceAboveTriple:0,frostReleasedAboveTripleSteps:0},energy:Object.fromEntries(energyKeys.map(k=>[k,0])),gross:Object.fromEntries(grossKeys.map(k=>[k,0]))};
}
function add(A,z,s){
 A.steps++;A.maxMass=Math.max(A.maxMass,Math.abs(s.W+s.B+s.S+s.F-s.M0),Math.abs(z.massResidual));A.maxStepEnergy=Math.max(A.maxStepEnergy,Math.abs(z.energyResidual));A.maxColumnRatio=Math.max(A.maxColumnRatio,z.dryColumnRatio);
 A.domain.normalizedCap+=+z.valid.monolayerLimited;A.domain.iceLimit+=+z.valid.frostLimited;A.domain.outsidePhoenixP+=+!z.valid.withinPhoenixRange;A.domain.pressureGuard+=+z.valid.pressureGuardLimited;A.domain.windFallback+=+z.usedFallback;A.domain.columnExceed+=+(z.dryColumnRatio>1+1e-10);A.domain.saturated+=+(z.rhIce!==null&&z.rhIce>=99.999);A.domain.iceAboveTriple+=+z.iceAboveTriple;A.domain.frostReleasedAboveTripleSteps+=+(z.frostReleasedAboveTriple>0);
 for(const k of energyKeys)A.energy[k]+=z[k];
 for(const [k,v]of Object.entries({condF:z.dF,sublF:-z.dF,ads:z.dS,des:-z.dS,BtoA:z.dTrans,AtoB:-z.dTrans}))A.gross[k]+=Math.max(0,v);
}
function packed(A){return {...A,energy:Object.fromEntries(Object.entries(A.energy).map(([k,v])=>[k,round(v,8)])),gross:Object.fromEntries(Object.entries(A.gross).map(([k,v])=>[k,round(v,12)]))};}
function saveLedger(s,z,A,uid,segId){
 return {uid,segment:segId,p:round(z.p,10),vmrPpm:round(z.vmrPpm,6),skin:round(s.skin,6),air:round(s.air,6),P:round(s.P,6),rhIce:round(z.rhIce,6),rhLiquid:round(z.rhLiquid,6),
 W:round(s.W,12),B:round(s.B,12),S:round(s.S,12),F:round(s.F,12),total:round(s.W+s.B+s.S+s.F,12),D:round(s.D,9),Db:round(s.Db,9),volumeA:round(z.volumeA,6),delta:packed(A)};
}
export function run(rawArrays,{selected=bank,coreLedger=true}={}){
 const rows=normalize(rawArrays),segs=segments(rows),obs=rows.filter(z=>z.hum),idx=new Map(obs.map((z,i)=>[z.uid,i])),pred={},ledger={},cases={};
 const coreNames=new Set(['J97','ZQ97'].flatMap(m=>['fixed','transport','frost','sorption','combined'].map(k=>`${m}_H100_d10_${k}`)));
 for(const cfg of selected){
  const p=Array(obs.length).fill(null),vmr=Array(obs.length).fill(null),support=Array(obs.length).fill(null),marks=Array(obs.length).fill(0),phaseUse=Array(obs.length).fill(null),desc=[],track=coreLedger&&coreNames.has(cfg.name),trace=[],total=accum();
  for(const seg of segs){
   const initial=seg.rows[0],r=initial.row,m0=met(initial,cfg),height=cfg.height==='sensor'?(r.site==='Phoenix'?2:1.45):cfg.height;
   let s=init({...m0,p:r.pH2OPa},{...cfg,height});
   if(s===null){desc.push({segment:seg.id,site:r.site,type:seg.type,split:r.split,reason:'opening gas volume/cap/gradient conditional geometry incompatible'});continue;}
   const opening=snap(s),A=accum(),observationsAfterOpen=[],predictedBySol=new Map(),initialUid=initial.uid;
   for(let j=1;j<seg.rows.length;j++){
    const a=seg.rows[j-1],b=seg.rows[j],ma=met(a,cfg),mb=met(b,cfg),dt0=b.row.elapsedSec-a.row.elapsedSec,N=Math.ceil(dt0/cfg.maxStep),dt=dt0/N,bin=accum();let z=null;
    for(let k=1;k<=N;k++){z=step(s,interp(ma,mb,k/N),dt,cfg);add(A,z,s);add(bin,z,s);add(total,z,s);}
    const key=b.row.sol,old=predictedBySol.get(key)??{n:0,strict:0,firstHour:b.row.ltstHour,lastHour:b.row.ltstHour,hours:[]};old.n++;old.strict+=+b.strict;old.lastHour=b.row.ltstHour;old.hours.push(b.row.ltstHour);predictedBySol.set(key,old);
    if(track)trace.push(saveLedger(s,z,bin,b.uid,seg.id));
    if(b.hum){const h=idx.get(b.uid);p[h]=round(z.p,12);vmr[h]=round(z.vmrPpm,7);support[h]=seg.id;observationsAfterOpen.push(h);
      phaseUse[h]=[round(s.F,12),round(s.S,12),round(z.rhIce,5),round(z.rhLiquid,5)];
    }
   }
   const nObsSol=new Map();for(const h of observationsAfterOpen){let sr=obs[h].row.sol;nObsSol.set(sr,(nObsSol.get(sr)??0)+1);}
   for(const h of observationsAfterOpen){const rr=obs[h].row,q=predictedBySol.get(rr.sol),binPerSol=1440/(rr.binMinutes??20);
    const complete=q&&q.n>=.95*binPerSol&&q.firstHour<=1&&q.lastHour>=23&&nObsSol.get(rr.sol)>=6;
    // 1=partial exploratory; 2=complete meteorology but proxy/conditional; 3=strict complete observed-ground.
    marks[h]=complete?(seg.type==='measured-skin'&&q.strict>=.95*binPerSol?3:2):1;
    // Extrapolation beyond adopted numerical sorption bound disqualifies this segment's physical interpretation.
    if(cfg.sorb&&A.domain.pressureGuard>0)marks[h]=1;
   }
   desc.push({segment:seg.id,site:r.site,type:seg.type,split:r.split,openingUid:initialUid,startSol:r.sol,endSol:seg.rows.at(-1).row.sol,height0:height,partnerHeight0:round(s.partnerHeight0,8),opening,end:snap(s),totalWater:s.M0,openingSoilGasRatio:s.adsInitial/Math.max(1e-30,s.vaporInitial),nObs:observationsAfterOpen.length,predictedBins:seg.rows.length-1,ledger:packed(A)});
  }
  pred[cfg.name]={p,vmr,segment:support,marks,phaseUse};cases[cfg.name]={cfg,segments:desc,totals:packed(total)};if(track)ledger[cfg.name]=trace;
 }
 const obsOut=obs.map(o=>{const r=o.row,P=r.pPa,skin=o.type==='measured-skin'?r.tSurfaceK:r.tAirK,ps=fin(skin)?psIce(skin):null;return{uid:o.uid,site:r.site,sol:r.sol,split:r.split,lt:r.ltstHour,Ls:r.ls,solarPhase:r.phase,observedP:r.pH2OPa,pError:r.pH2OErrorPa??null,observedVMR:r.vmrPpm??null,vmrError:r.vmrErrorPpm??null,pPa:P??null,tAir:r.tAirK??null,tSkin:skin??null,type:o.type,strict:o.strict,obsRHiceGround:o.type==='measured-skin'&&ps!==null?100*r.pH2OPa/ps:null,obsRHiceAirProxy:o.type==='air-as-skin-proxy'&&ps!==null?100*r.pH2OPa/ps:null,tSkinError:o.type==='measured-skin'?r.tSurfaceErrorK??null:null,obsRHiceSensor:r.rhIcePctSensor??null,authorP:r.authorPH2OPa??null,authorVMR:r.authorVmrPpm??null,authorVMRError:r.authorVmrErrorPpm??null,timeGapMin:o.timeGapMin};});
 const geometry=segs.map(s=>({id:s.id,site:s.site,split:s.split,type:s.type,n:s.rows.length,openingUid:s.rows[0].uid,lastUid:s.rows.at(-1).uid,solStart:s.rows[0].row.sol,solEnd:s.rows.at(-1).row.sol}));
 return{predictions:{units:'p in Pa; vapor mixing ratio ppm; phaseUse array = local H2O frost F kg/m², adsorbed S kg/m², RHice %, RHliquid %. F is water frost only, not dry ice. marks 0=not predicted/opening; 1=partial/guard-limited, 2=complete forcing but proxy/conditional, 3=strict full observed-ground; observations first opening excluded.',rows:obsOut,cases:pred},ledger,summary:{schema:'q19.water.1',geometry,nInputRows:rows.length,nHumidityRows:obs.length,nMeteorologySegments:segs.length,cases}};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const src=process.argv.slice(2);if(src.length<1)throw Error('supply reduced observation JSON(s)');const selectedNames=process.env.Q19_CASES?.split(','),selected=selectedNames?bank.filter(x=>selectedNames.includes(x.name)):bank;if(selectedNames&&selected.length!==selectedNames.length)throw Error('unknown Q19 case');
 const inputs=src.map(p=>({p,raw:p.endsWith('.gz')?gunzipSync(fs.readFileSync(p)):fs.readFileSync(p)})),raws=inputs.map(o=>JSON.parse(o.raw).rows);
 if(raws.some(a=>!Array.isArray(a)))throw Error('expected .rows');
 const out=process.env.Q19_OUT??path.join(here,'work');fs.mkdirSync(out,{recursive:true});
 const z=run(raws,{selected,coreLedger:process.env.Q19_LEDGER!=='0'});
 const save=(file,v)=>{const a=Buffer.from(JSON.stringify(v)+'\n');fs.writeFileSync(path.join(out,file),gzipSync(a,{level:6}));return sha(a);};
 const sourceSHA=inputs.map(o=>({file:path.basename(o.p).replace(/\.gz$/,''),sha:sha(o.raw)}));z.summary.sourceSHA=sourceSHA;
 z.summary.rawPredictionSHA=save('predictions.json.gz',z.predictions);
 z.summary.rawLedgerSHA=save('core-ledger.json.gz',z.ledger);save('case-summaries.json.gz',z.summary);
 console.log('Q19 cases',selected.length,'segments',z.summary.nMeteorologySegments,'humidity',z.summary.nHumidityRows);
}
