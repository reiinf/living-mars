
import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';import {fileURLToPath,pathToFileURL} from 'node:url';
import {KG,YEAR,DAY,G,A,L,init,step,pp,caps,sumQ,init2,step2,replaceAir,state2,CP,TR} from './twolayer.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),up=path.resolve(here,'../../../..');
const base=process.env.MARS_ROOT?path.resolve(process.env.MARS_ROOT):[up,path.resolve(here,'../mars-live-0919')].find(x=>fs.existsSync(path.join(x,'assets/mola-height.bin'))&&fs.existsSync(path.join(x,'docs/research/Q-10/carbon')));
if(!base)throw Error('MARS_ROOT must be exact 0.9.19 or installed research checkout');
const frozen=process.env.MARS_ROOT||!fs.existsSync(path.join(base,'docs/research/frozen-v8/src/world.js'))?base:path.join(base,'docs/research/frozen-v8');
export const mola=fs.readFileSync(path.join(base,'assets/mola-height.bin'));
const hash=b=>createHash('sha256').update(b).digest('hex');
const specRaw=fs.readFileSync(path.join(frozen,'data/world.json'));
const manifest=JSON.parse(fs.readFileSync(new URL('./v8-sha256.json',import.meta.url)));
for(const [f,h] of Object.entries(manifest))if(hash(fs.readFileSync(path.join(frozen,f)))!==h)throw Error('wrong VIII input '+f);
if(hash(mola)!=='991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616')throw Error('MOLA asset differs');
const api=async file=>import(pathToFileURL(path.join(frozen,'src',file)).href);
const {openAtmosphere,stepAtmosphere}=await api('atmosphere.js'),{createWorld,DAY:MS}=await api('world.js'),{v6Escape}=await api('species-escape.js');
export const spec=JSON.parse(specRaw),canonicalQ=openAtmosphere(6.36,.008268,260).air;
const q10=path.join(base,'docs/research/Q-10/carbon');
const obsPress=fs.readFileSync(path.join(q10,'vl_avep.dat'));
if(hash(obsPress)!=='6307b96c1a211b36b5d9001a5efeeb1b6ab4407e06f95aa18d667c38c52acd30')throw Error('Viking pressure differs');
const vtemp=JSON.parse(fs.readFileSync(new URL('./viking-temperature.json',import.meta.url)));
const range=a=>[Math.min(...a),Math.max(...a)],mean=a=>a.reduce((z,x)=>z+x,0)/a.length,med=a=>{let b=[...a].sort((a,b)=>a-b);return b.length%2?b[b.length>>1]:(b[b.length/2-1]+b[b.length/2])/2;};
const ad=(a,b)=>Math.abs((a-b+540)%360-180),rmse=(a,b)=>Math.sqrt(mean(a.map((x,i)=>(x-b[i])**2))),scale=a=>(Math.max(...a)-Math.min(...a))/mean(a);
const bins=(rows,fn)=>Array.from({length:36},(_,i)=>{const a=rows.filter(z=>Math.floor(z.ls/10)===i).map(fn);return a.length>=3?med(a):null;});
function obsStation(id,y){const r=obsPress.toString().trim().split(/\r?\n/).map(x=>x.trim().split(/\s+/)).filter(v=>v[0]===id&&+v[1]===y&&+v[4]>0&&v[16]==='BB'&&+v[15]>=0&&+v[15]<=.001).map(v=>({ls:+v[2],p:+v[4]}));return {p:bins(r,z=>z.p),days:r.length};}
function scorePressure(model,obs){const idx=obs.map((v,i)=>v!==null&&model[i]!==null?i:-1).filter(i=>i>=0),x=idx.map(i=>model[i]),y=idx.map(i=>obs[i]),mx=mean(x),my=mean(y);
 const cov=mean(x.map((v,i)=>(v-mx)*(y[i]-my))),corr=cov/Math.sqrt(mean(x.map(v=>(v-mx)**2))*mean(y.map(v=>(v-my)**2)));const vv=idx.filter(i=>i>=9&&i<=19),i=vv.reduce((j,i)=>model[j]<model[i]?j:i),j=vv.reduce((j,i)=>obs[j]<obs[i]?j:i);
 return {validBins:idx.length,corr,modelMinimum:10*i+5,measuredMinimum:10*j+5,modelRelativeRange:scale(x),obsRelativeRange:scale(y)};}
const configs={q10:{legacy:true},sameD:{D0:.015,Dpower:1},zeroD:{D0:0},estm:{D0:.114913,Dpower:.4},fixedKappa:{D0:.114913,Dpower:1},lowOpacity:{D0:.015,Dpower:1,tauHi:.265},weakD:{D0:.0075,Dpower:1,tauHi:.265}};
export function modern(cfg={},outPath=null){
 const {legacy=false,...c}=cfg,s=(legacy?init:init2)(mola,{...canonicalQ,co2:2.83e16/KG},{depthScale:2,iceInertia:800,...c,orbit:'modern'});
 const go=legacy?step:step2,rows=[];
 let capsLast;
 for(let j=0;j<12*YEAR/s.c.dt;j++){
  const ls=go(s);if(j<11*YEAR/s.c.dt)continue;
  const ci=caps(s),dist=[0,0];for(let i=0;i<s.N;i++){let b=s.bands[i],h=b.lat>0?0:1,edge=h?73:75;const lo=Math.min(Math.abs(b.lo),Math.abs(b.hi)),hi=Math.max(Math.abs(b.lo),Math.abs(b.hi)),r=Math.PI/180;
    if(lo<edge)dist[h]+=s.cols[i].m*b.w*.0371*(Math.sin(Math.min(edge,hi)*r)-Math.sin(lo*r))/(Math.sin(hi*r)-Math.sin(lo*r));}
  const ground=s.cols.map(col=>col.T[0]),air=legacy?null:Array.from(s.air),ice=s.cols.map(col=>col.m),F=legacy?null:s.lastFlux;
  rows.push({ls,ci,p:sumQ(s.q),dist,ground,air,ice,F});
 }
 const capsPeak=[0,1].map(i=>{let z=rows.reduce((z,n)=>z.ci[i]>n.ci[i]?z:n);return {peakE15:z.ci[i]*KG/1e15,ls:z.ls,portionEquatorward:z.ci[i]?z.dist[i]/z.ci[i]:null};});
 const p=bins(rows,r=>r.p),pressureHold=scorePressure(p,obsStation('VL2',2).p);
 const p2=v=>v.corr>=.85&&ad(v.modelMinimum,v.measuredMinimum)<=15&&Math.abs(v.modelRelativeRange-v.obsRelativeRange)<=.06;
 const pass={south:Math.abs(capsPeak[1].peakE15-6.6)<=.6&&ad(capsPeak[1].ls,160)<=15,north:Math.abs(capsPeak[0].peakE15-3.5)<=.875&&ad(capsPeak[0].ls,340)<=20,mola:capsPeak.every(v=>v.portionEquatorward>.5),pressure:p2(pressureHold)};
 const nearest=(ls)=>rows.reduce((a,b)=>ad(a.ls,ls)<ad(b.ls,ls)?a:b);
 const iLat=lat=>Math.max(0,Math.min(s.N-1,Math.floor((lat+90)/180*s.N)));
 const olr=legacy?null:mean(rows.map(r=>r.F.olr)),absorbed=legacy?null:mean(rows.map(r=>r.F.absorbed)),airTrop=legacy?null:[0,1,2,3].map(qtr=>mean(rows.filter(r=>Math.floor(r.ls/90)===qtr).map(r=>{
  let sx=0,w=0;s.bands.forEach((g,i)=>{if(Math.abs(g.lat)<30){const f=g.w*g.pFactor;sx+=f*r.air[i];w+=f;}});return sx/w;})));
 const trop=legacy?null:{model:airTrop,observedPsHalf:[207,214.5,211.1,211.2],RMSE:rmse(airTrop,[207,214.5,211.1,211.2]),note:'reported tropic ps/2 (Mendoza et al Fig 6), diagnostic versus whole-column T'};
 const viking={};if(!legacy)for(const [station,obs] of Object.entries(vtemp.stations)){let la=station.startsWith('VL1')?22.27:47.67,mi=iLat(la),model=bins(rows,z=>z.air[mi]),a=obs.map(r=>model[Math.floor(r[0]/10)]),b=obs.map(r=>r[2]);viking[station]={n:b.length,rmse:rmse(a,b),bias:mean(a.map((x,i)=>x-b[i])),modelRange:range(a),dataRange:range(b),note:'layer-wide vs local mast proxy, not identical T observation'};}
 const ro=[];if(!legacy)for(const file of ['3135c15a.tps','5091l4ba.tps']){
    const raw=fs.readFileSync(new URL('./'+file,import.meta.url));if(hash(raw)!==({'3135c15a.tps':'4cb4e3633d7d858e20e14c36bdec07f29b38d305884c1b80f0e3479b176ffdbf','5091l4ba.tps':'444d8712859701afa0ca7f6f8fdbb2e67dc177f6ed803986c60158e301dd1572'}[file]))throw Error('RO input differs');const lines=raw.toString().trim().split(/\r?\n/).filter(z=>z.trim()),h=lines[0].split(','),z=lines.slice(1).map(l=>l.split(',').map(Number)),ps=+h[16],pHead=z[0][4],last=z.at(-1),d=[...z.map(r=>[r[4],r[6]])];
    let E=(ps-pHead)*d[0][1]+last[4]*last[6];for(let i=1;i<d.length;i++)E+=(d[i-1][0]-d[i][0])*(d[i-1][1]+d[i][1])/2;
    // PDS TPS label: Ls column 14, LTST column 21 (0-based 13 and 20).
    // Columns 23/24 are Sun-Earth-spacecraft and DSN elevation angles.
    ro.push({file,ls:+h[13],lat:+h[7],localTime:+h[20],psPa:ps,observedColT:E/ps,modelColT:nearest(+h[13]).air[iLat(+h[7])],coverage:(pHead-last[4])/ps});
 }
 if(outPath)fs.writeFileSync(outPath,'model_day,midstep_Ls_deg,'+s.bands.flatMap(b=>['groundK','airK','CO2iceKgM2'].map(k=>k+'_'+b.lo+'_'+b.hi)).join(',')+'\n'+rows.map((r,j)=>[j+1,r.ls,...s.bands.flatMap((b,i)=>[r.ground[i],r.air[i],r.ice[i]])].map(x=>Number(x).toFixed(6)).join(',')).join('\n')+'\n');
 if(!legacy)pass.olr=Math.abs(olr-111.7)<=2.4;
 const flux=legacy?null:{globalNetLatentWm2:range(rows.map(r=>r.F.latentCO2Wm2)),globalMeanLatentWm2:mean(rows.map(r=>r.F.latentCO2Wm2)),olr,absorbed,maxStepClosureJm2:s.maxClosure,maxEnergyClosure:s.maxLocal,maxPhaseSensibleFlux:s.maxSensFlux,maxTransport:s.maxDNet,maxMass:s.maxME};
 return {cfg,capsPeak,pressureHold,pass,trop,viking,ro,flux,pressureRange:range(rows.map(z=>z.p))};
}
export function reference(h){
 const w=createWorld(spec),p=[];let endHeat=0,spent=0;
 for(let i=0;i<=h;i++){
  const z=w.sample(w.epoch+i*MS),r=z.atmosphere.state,f=z.atmosphere.flows,oxy=r.air.o2+f.degassed.o2;
  p.push([z.daily.weather,z.daily.heat,oxy?f.bound.o2/oxy:0,sumQ(f.degassed),z.pressure,sumQ(r.deep),z.temp]);
  if(z.daily.heat>0)endHeat=i+1;spent+=z.daily.heat;
 }return {p,endHeat,spent};
}
function ledgerSrc(ledger,dm){const total=sumQ(ledger.deep);if(dm<0||dm>total+1e-8)throw Error('deep overdraw');
 for(const k in ledger.deep){let x=total?Math.min(ledger.deep[k],ledger.deep[k]*dm/total):0;ledger.deep[k]-=x;ledger.air[k]+=x;}}
export function replay(ref,opts={}){
 const {h=6870,impact=true,phase=true,heatUnitJ=2e6,...cfg}=opts,s=init2(mola,canonicalQ,{...cfg,orbit:'world',phase});for(const col of s.cols)col.T.fill(273.15+spec.genesis.temperatureC);s.air.fill(273.15+spec.genesis.temperatureC);
 let led=openAtmosphere(6.36,.008268,260),carry=null;
 const species=()=>Object.fromEntries(Object.keys(s.q).map(k=>[k,Object.values(led).reduce((t,r)=>t+r[k],k==='co2'?caps(s).reduce((a,b)=>a+b,0):0)]));
 const initial=species(),total0=sumQ(initial),res0={mass:0,species:0,capMin:Infinity},last=[],samples=[];
 let heat=0,source=0,first=null,dP=0,minP=Infinity,maxP=0,heatAfter=0,cond=0,subl=0,maxIce=0,externalEnergy=0;
 const capture=d=>{const ca=caps(s),Tg=s.bands.reduce((a,b,i)=>a+b.w*s.cols[i].T[0],0),Ta=s.bands.reduce((a,b,i)=>a+b.w*s.air[i],0);return {day:d,P:sumQ(s.q),pCO2:pp(s.q),capN:ca[0],capS:ca[1],globalTgK:Tg,globalTaK:Ta,deep:sumQ(led.deep),controlP:ref.p[d][4],controlTC:ref.p[d][6]};};samples.push(capture(0));
 const key=new Set([1,8,45,75,180,365,687,ref.endHeat,3652,h]);
 for(let i=0;i<h;i++){
  const [weather,hK,ox,fV8,pV8]=ref.p[i],dm=impact?fV8:0;source+=dm;ledgerSrc(led,dm);
  const g=stepAtmosphere(led,{weather,volatiles:0,initialGasMbarEq:260,oxygenOxidationFraction:ox,escapeOperator:v6Escape,compensateEscape:true,escapeCarry:carry});
  carry=g.escapeCarry;led=g.state;externalEnergy+=replaceAir(s,led.air);const dH=impact?hK:0,ir=dH*heatUnitJ/DAY;heat+=dH;
  if(i>=ref.endHeat)heatAfter+=dH;
  for(let j=0;j<1/s.c.dt;j++){step2(s,{heatW:ir});if(i>=h-YEAR){for(let n=0;n<s.N;n++){const f=s.Dm[n]*s.bands[n].w*G/100;if(f>0)cond+=f;else subl-=f;}}}
  led.air={...s.q};
  const tot=species(),p=sumQ(s.q),ca=caps(s);
  res0.mass=Math.max(res0.mass,Math.abs(sumQ(tot)-total0));res0.species=Math.max(res0.species,...Object.keys(tot).map(k=>Math.abs(tot[k]-initial[k])));res0.capMin=Math.min(res0.capMin,...s.cols.map(c=>c.m));
  if(!phase&&impact)dP=Math.max(dP,Math.abs(p-ref.p[i+1][4]));
  if(first===null&&ca[0]+ca[1]>1e-8)first=i+1;minP=Math.min(minP,p);maxP=Math.max(maxP,p);maxIce=Math.max(maxIce,ca[0]+ca[1]);
  if(i>=h-YEAR)last.push([p,ca[0],ca[1]]);
  if(key.has(i+1))samples.push(capture(i+1));
 }
 const pR=range(last.map(a=>a[0]));
 return {opts,first,deepEnd:sumQ(led.deep),heatDegreeEq:heat,heatInjectedJm2:heat*heatUnitJ,heatUsedAfterBaseline:heatAfter,sourceIntegratedMbar:source,maxIce,totalPRange:[minP,maxP],lastYear:{P:pR,swing:pR[1]-pR[0],capN:range(last.map(a=>a[1])),capS:range(last.map(a=>a[2])),cond,subl},res0,maxEnergyJm2:s.maxClosure,maxLocal:s.maxLocal,maxSensibleWm2:s.maxSensFlux,maxSourceClosureMbar:dP,airBoundaryEnthalpyJm2:externalEnergy,samples};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const mode=process.argv[2]||'modern';let rows={};
 if(mode==='modern'){
  for(const [id,c] of Object.entries(configs)){rows[id]=modern(c,id==='sameD'&&process.argv[3]?process.argv[3]:null);console.error(id,rows[id].pressureHold,rows[id].flux?.olr);}
 } else if(mode==='world'){
  const long=36525,short=6870,ref=reference(long);
  for(const [id,opts] of Object.entries({dry:{h:long,phase:false},noImpact:{h:short,impact:false},sameD:{h:long},estm:{h:long,D0:.114913,Dpower:.4},sameDShort:{h:short},zeroD:{h:short,D0:0},weak:{h:short,D0:.0075,tauHi:.265},noHeat:{h:short,heatUnitJ:0},siAnalog:{h:short,heatUnitJ:1.008e17/(A*600)},refined:{h:short,n:72,dt:.5},weakRefined:{h:short,n:72,dt:.5,D0:.0075,tauHi:.265}})){rows[id]=replay(ref,opts);console.error(id,rows[id].lastYear,rows[id].maxEnergyJm2);}
  rows.meta={endHeat:ref.endHeat,spent:ref.spent,baselineCommit:'07918cf526273149ae6f79199d6674e51861ac09',worldHash:hash(specRaw)};
 }else throw Error('mode');
 console.log(JSON.stringify(rows,null,2));
}

