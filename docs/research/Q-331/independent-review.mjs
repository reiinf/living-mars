// Q331 independent dry-atmosphere projection and dimensional arithmetic.
// Usage node independent-review.mjs REPO. No integration of hydrology, no altered physics.
// Does not estimate actual underground energy from temperature equivalents.
import fs from 'node:fs'; import crypto from 'node:crypto'; import assert from 'node:assert/strict'; import path from 'node:path'; import {fileURLToPath,pathToFileURL} from 'node:url';
const repo=path.resolve(process.argv[2]||process.cwd()),base=path.dirname(fileURLToPath(import.meta.url));
const sha=b=>crypto.createHash('sha256').update(b).digest('hex');
assert.equal(sha(fs.readFileSync(path.join(base,'PROTOCOL.md'))),'b40674f2c589533bfaee3d57faff4a079e3cf3b2b9ad63e0683e7c44f60c94d7');
const index=JSON.parse(fs.readFileSync(path.join(repo,'data/checkpoints/index.json')));
for(const [f,h] of [...index.engineFiles,['data/world.json',index.worldSha256],['data/observation-clock.json',index.clockSha256]])assert.equal(sha(fs.readFileSync(path.join(repo,f))),h);
const {resolvedAirStep}=await import(pathToFileURL(path.join(repo,'src/airclimate.js')).href); 
const {openAtmosphere,ATMOSPHERE_SPECIES}=await import(pathToFileURL(path.join(repo,'src/atmosphere.js')).href);
let sbytes=fs.readFileSync(path.join(base,'sources/SOURCES.json'));
assert.equal(crypto.createHash('sha256').update(sbytes).digest('hex'),'50ee9603a703c4c67452e6b11151f8d1155812531909ff53dbb193d74f9a3202')
let table=JSON.parse(sbytes).gas_thermochemistry.entries,w=JSON.parse(fs.readFileSync(path.join(repo,'data/world.json')));
const c=w.chapters[0],gen=w.genesis,startO=gen.pressureMbar*.0013;
const labels={co2:'CO2',n2:'N2',ar:'Ar',o2:'O2',co:'CO'},keys=Object.keys(labels),sum=xs=>xs.reduce((a,b)=>a+b,0),R=8.31446261815324;
const mol=(stocks,k)=>stocks[k]*100/3.71/(ATMOSPHERE_SPECIES[k].molarMass*1e-3);
const ts=[[200,'cp_200'],[250,'cp_250'],[298.15,'cp_29815'],[300,'cp_300']];
let knots=Object.fromEntries(keys.map(k=>[k,ts.filter(([_,v])=>Object.hasOwn(table[labels[k]],v)).map(([t,v])=>[t,table[labels[k]][v]])]));
function bandcp(k,T){assert(T>=200&&T<=300);const vv=knots[k];let a=vv.findIndex(x=>x[0]>=T);if(a===0)return vv[0][1];let b=vv[a-1],e=vv[a];return b[1]+(T-b[0])/(e[0]-b[0])*(e[1]-b[1]);}
// Integral uses a midpoint rule EXACT for each linear-polynomial subsegment and signed direction.
function h(k,a,b){if(b<a)return -h(k,b,a);let split=[a,...knots[k].map(x=>x[0]).filter(t=>t>a&&t<b),b];return sum(split.slice(1).map((u,i)=>(u-split[i])*bandcp(k,(u+split[i])/2)))};
let s={day:0,temp:gen.temperatureC,pressure:gen.pressureMbar,oxygenMbar:startO,geology:{gas:w.geology.gasMbarEq,heat:w.geology.heatDegreeEq},gasState:openAtmosphere(gen.pressureMbar,startO,w.geology.gasMbarEq)};
function weather(day){let n=Math.imul(w.seed+day*101+4*113,0x45d9f3b);n=Math.imul(n^(n>>>16),0x45d9f3b);return .88+.16*((n^(n>>>16))>>>0)/4294967296+.04*Math.sin(day*.27)}
const atcap=(stock,T)=>sum(keys.map(k=>mol(stock,k)*bandcp(k,T)));
const cap0=atcap(s.gasState.air,s.temp+273.15);let used=0,thermalProjection=0,maxGauge=0,maxIceMass=0;
for(let day=0;day<=233;day++){
 let a=resolvedAirStep(s,c,weather(day+1),w.geology),old=s.gasState.air,neo=a.gasState.air,To=s.temp+273.15,Tn=a.temp+273.15;assert.equal(old.other,0);assert.equal(neo.other,0);
 const net=To===Tn?0:sum(keys.map(k=>mol(neo,k)*h(k,To,Tn))),Cp=Tn===To?atcap(neo,To):net/(Tn-To),Cv=Cp-R*sum(keys.map(k=>mol(neo,k))),capA=atcap(old,To);
 const components=[a.heatSupply,a.greenhouse,a.cooling,Tn-To],projection=components.map(x=>Cp*x/86400),smallCv=components.map(x=>Cv*x/86400);
 const refs=[200,250].map(ref=>{const mterm=sum(keys.map(k=>(mol(neo,k)-mol(old,k))*h(k,ref,To)));const Hchange=sum(keys.map(k=>mol(neo,k)*h(k,ref,Tn)-mol(old,k)*h(k,ref,To)));maxGauge=Math.max(maxGauge,Math.abs((net+mterm)-Hchange));return [ref,mterm/86400,Hchange/86400]});
 if([0,32,100,150,178,224,233].includes(day))console.log('age',day,'P',s.pressure,a.pressure,'m',s.pressure*100/3.71,a.pressure*100/3.71,'preCp',capA,'postCpSec/CvSec',Cp,Cv,'W/m² cp h/g/c/net',projection,'Cv',smallCv,'mass-equivalent term and total',refs)
 if(day<233){used+=a.heatSupply;thermalProjection+=Cp*a.heatSupply;}
 else console.log('historical used',used,'left',s.geology.heat,'projection',thermalProjection,'fixed genesis vs end',cap0*used,capA*used,'capacity ratio',capA/cap0,'max gauge residual',maxGauge);
 s={day:day+1,temp:a.temp,pressure:a.pressure,oxygenMbar:a.oxygenMbar,geology:{gas:a.gasDiagnostics.totals.deep,heat:Math.max(0,s.geology.heat-a.heatSupply)},gasState:a.gasState,escapeCarry:a.escapeCarry};
}

assert.ok(maxGauge<1e-5);
