/* One-way phase sensitivity driven by Q11 carbon's *modelled*, not measured,
 * two-temperature annual profile. Energy response is deliberately not applied.
 * This is neither the fully coupled solver nor a new canonical trajectory.
 */
import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';
import {fileURLToPath,pathToFileURL} from 'node:url';import {gunzipSync} from 'node:zlib';
import {R,G,L,AREA,DAY,grid,transport,fluxH2O,polarPatches,iceOnlyValid} from './transport.mjs';
import {observations,scorePfs,reducer} from './score.mjs';
const arg=process.argv.slice(2),here=path.dirname(fileURLToPath(import.meta.url));
function existing(arr){return arr.find(p=>fs.existsSync(p))??(()=>{throw Error('missing immutable input')})();}
const hash=b=>createHash('sha256').update(b).digest('hex'),read=(p,h)=>{const a=fs.readFileSync(p);if(hash(a)!==h)throw Error('source mismatch '+p);return a;};
const csvPath=arg.find(x=>!x.startsWith('--'))??existing([path.join(here,'../carbon/modern-joint.csv'),path.join(here,'../carbon/modern-joint.csv.gz'),path.join(here,'../mars-q11-carbon/modern-joint.csv')]);
const csvHash='f883b5bf45ddda2299ba3f5aa5fadf9ca0394abc55dac077b70c7f08efc17a6a',raw=csvPath.endsWith('.gz')?gunzipSync(fs.readFileSync(csvPath)):fs.readFileSync(csvPath);
if(hash(raw)!==csvHash)throw Error('wrong Q11 carbon snapshot');
const root=existing([path.join(here,'../../../../'),path.join(here,'../mars-live-0919')].map(p=>path.join(p,'assets/mola-height.bin')));
const mola=read(root,'991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616');
const q10=existing([path.join(here,'../../Q-10/water/'),path.join(here,'../mars-live-0919/docs/research/Q-10/water/')]);
const {polarInventory,genesis}=await import(pathToFileURL(path.join(q10,'water.mjs')));
const frozen=existing([path.join(here,'../../frozen-v8/'),path.join(here,'../mars-q11-release/docs/research/frozen-v8/')]);
read(path.join(frozen,'src/atmosphere.js'),'5ebd91c6c79080a54dfbd085d9fa399a0e8dbad00fad67f860fb2f785e99d315');
const {openAtmosphere}=await import(pathToFileURL(path.join(frozen,'src/atmosphere.js')));
const q={...openAtmosphere(6.36,.008268,260).air,co2:2.83e16*G/AREA/100},mol={co2:44.0095,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40};
const sum=x=>x.reduce((a,b)=>a+b,0),q0=sum(Object.values(q)),mdNonCO2=sum(Object.entries(q).filter(([k])=>k!=='co2').map(([k,v])=>v/mol[k])),rad=Math.PI/180;
const bands=grid(),A=bands.map(b=>b.w*AREA),y=bands.map(b=>b.lat),f=bands.map(b=>{
 let sz=0,ws=0;for(let j=(90-b.hi)*2;j<(90-b.lo)*2;j++){let zm=0;for(let x=0;x<720;x++)zm+=125*mola[j*720+x]-10000;let y=Math.cos((90-(j+.5)/2)*rad);ws+=y;sz+=y*zm/720;}return Math.exp(-(sz/ws)/10300);});
const norm=sum(f.map((v,i)=>v*bands[i].w));f.forEach((v,i)=>f[i]/=norm);
const rows=raw.toString().trim().split(/\r?\n/).slice(1).map(l=>l.split(',').map(Number));
const inv=polarInventory(),aggreg=genesis().cells,O=observations(aggreg,path.join(q10,'inputs/h2o_ls_lat.tab'));
const conditions={noTransport:{KAphelion:0,KPerihelion:0,Ueq:0},seasonal:{Ueq:0},paired:{Ueq:.03},pairedMask:{Ueq:.03,mask:true}};
function go(cfg){
 const W=A.map(a=>a*.01),{sourceA,mass0}=polarPatches(A,inv); // finite polar patches; no extra ice
 const ice=A.map((a,i)=>[{A:sourceA[i],m:mass0[i],buried:0,covered:false},{A:a-sourceA[i],m:0,buried:0,covered:false}]),mobile0=sum(W)+sum(mass0),reports={};let closure=0,maxLocalLatent=0,globalPeakLatent=0;
 for(let year=1;year<=20;year++){
   const counts=Array(72).fill(0),T=bands.map(b=>({...b,data:Array(72).fill(0)}));let eqN=0,eqS=0,meanAir=0;
   for(const r of rows){
      const ls=r[1],co2=Array.from({length:36},(_,i)=>r[4+3*i]),p=q0-G/100*sum(co2.map((m,i)=>m*bands[i].w)),
      dry=p*100,md=.001*p/(mdNonCO2+(p-(q0-q.co2))/mol.co2),press=f.map(x=>x*dry);
      let weightedLatent=0;
      for(let i=0;i<36;i++){
        const Ts=r[2+3*i],Ta=r[3+3*i],W0=W[i]/A[i],covered=cfg.mask&&co2[i]>0;let dmKg=0;
        for(const z of ice[i])if(z.A>0){
           if(!iceOnlyValid(Ts,z.m))return {invalid:"ice-only out of domain before phase exchange",year,Ls:ls,band:i,T:Ts,remainingKg:z.m};
           if(covered&&!z.covered)z.buried=z.m;
           if(!covered)z.buried=0;z.covered=covered;
           const available=Math.max(0,z.m-z.buried),rawDm=fluxH2O(Ts,{airKgM2:W0,iceKgM2:available/z.A,airT:Ta,dryPa:press[i],dryMolarKg:md,dt:DAY})*z.A,dm=Math.max(-W[i],Math.min(available,rawDm));
           if(!iceOnlyValid(Ts,z.m-dm))return {invalid:'ice-only out of domain',year,Ls:ls,band:i,T:Ts,remainingKg:z.m-dm};
           z.m-=dm;dmKg+=dm;W[i]+=dm;
        }
        maxLocalLatent=Math.max(maxLocalLatent,L*Math.abs(dmKg)/A[i]/DAY);
        weightedLatent+=-L*dmKg/AREA/DAY;
      }
      globalPeakLatent=Math.max(globalPeakLatent,Math.abs(weightedLatent));
      const tr=transport(W,A,y,ls,DAY,{...cfg,Pdry:press});for(let i=0;i<36;i++)W[i]=tr.airMass[i];eqN+=tr.eqN;eqS+=tr.eqS;
      const k=Math.floor(ls/5);counts[k]++;W.forEach((w,i)=>{T[i].data[k]+=1000*w/A[i]*610/(press[i]+G*w/A[i]);});meanAir+=sum(W)/rows.length;
      closure=Math.max(closure,Math.abs(sum(W)+sum(ice.flatMap(x=>x.map(z=>z.m)))-mobile0));
   }
   if([1,3,20].includes(year)){T.forEach(b=>b.data=b.data.map((v,k)=>v/counts[k]));reports[year]={score:scorePfs(reducer(T,aggreg),aggreg,O),meanAirKg:meanAir,eqN,eqS,maxLocalLatentWm2:maxLocalLatent,globalPeakLatentWm2:globalPeakLatent,closureKg:closure};}
 }
 return reports;
}
const results=Object.fromEntries(Object.entries(conditions).map(([k,v])=>[k,go(v)]));
const out=JSON.stringify({input:csvHash,source:'year12 modern Q11 carbon, 2-layer temperatures with failed polar T holdout; dry pressure reconstructed from same inventory and belt CO2 mass; MOLA factors and molecular composition fixed; not observed climate',note:'No H2O feedback; latent energy demand diagnosed, not supplied to system. No new water, no canonical VIII forcing.',results},null,2)+'\n';if(arg.includes('--write'))fs.writeFileSync(new URL('conditioned-results.json',import.meta.url),out);else process.stdout.write(out);
