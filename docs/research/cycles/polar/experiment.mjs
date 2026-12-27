import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';
import {DAY,YEAR,AREA,G,L,KG_PER_MBAR,begin,runStep,sumQ,partial,caps,capBurden,weights} from './polar.mjs';
export const defaultRoot=fileURLToPath(new URL('../../Q-07/living-mars/',import.meta.url));
export async function native(root=defaultRoot){
  const read=f=>JSON.parse(fs.readFileSync(path.join(root,f)));
  const get=f=>import(pathToFileURL(path.resolve(root,'src',f)).href);
  const pkg=read('package.json'),spec=read('data/world.json'),{createWorld,DAY:MS}=await get('world.js');
  const {stepAtmosphere}=await get('atmosphere.js'),{v6Escape}=await get('species-escape.js');
  if(spec.chapters.length!==1||spec.chapters[0].engine!=='climate-v6'||spec.chapters[0].fromDay!==0)throw Error('Requires single V6 retrospective baseline');
  const world=createWorld(spec),cache=[];
  return {version:pkg.version,spec,stepAtmosphere,v6Escape,sample:d=>world.sample(world.epoch+d*MS),boundary(d){
    if(!cache[d]){
      const x=world.sample(world.epoch+d*MS),o=x.atmosphere.state.air.o2+x.atmosphere.flows.degassed.o2;
      cache[d]={weather:x.daily.weather,heatK:x.daily.heat,
        // Measured V6 control-bound fraction; not a new H₂O/oxidation forecast.
        oxidation:o>0?x.atmosphere.flows.bound.o2/o:0};
    }return cache[d];
  }};
}
function stats(){return {pMin:Infinity,pMax:0,capPeak:[0,0],capMin:[Infinity,Infinity],peakDay:[null,null],rangeT:[Infinity,0],
  deposits:[0,0],sublimation:[0,0],netJm2:0,maxMassErr:0,maxEnergyErr:0,firstDep:null};}
function update(o,s,d,dt,fullMass,referenceMass,openingDay){
  const c=caps(s.ice),p=sumQ(s.q);
  o.pMin=Math.min(o.pMin,p);o.pMax=Math.max(o.pMax,p);
  for(let i=0;i<2;i++){if(c[i]>o.capPeak[i]){o.capPeak[i]=c[i];o.peakDay[i]=s.day-openingDay;}
    o.capMin[i]=Math.min(o.capMin[i],c[i]);}
  for(let i=1;i<5;i++){
    const pole=i<3?0:1,dm=s.delta[i]*weights[i]*G/100;
    o.deposits[pole]+=Math.max(0,dm);o.sublimation[pole]-=Math.min(0,dm);
    if(dm>1e-10&&o.firstDep===null)o.firstDep={absoluteDay:s.day,pole:pole?'south':'north'};
  }
  o.rangeT[0]=Math.min(o.rangeT[0],...s.T.slice(1));o.rangeT[1]=Math.max(o.rangeT[1],...s.T.slice(1));
  o.maxMassErr=Math.max(o.maxMassErr,Math.abs(fullMass-referenceMass));
  o.maxEnergyErr=Math.max(o.maxEnergyErr,...s.energyResidualLocalJm2.map(Math.abs));
  const drop=s.netFlux.reduce((a,f,i)=>a+f*dt*weights[i],0);o.netJm2+=drop;
}
function fmt(v,d=8){return typeof v==='number'?Number(v.toFixed(d)):Array.isArray(v)?v.map(x=>fmt(x,d)):v;}
function reportStats(o){const r={};for(const k of Object.keys(o))if(k!=='netJm2')r[k]=fmt(o[k],k.includes('Err')?14:7);return r;}
function enthalpy(s,C){return s.T.reduce((a,t,i)=>a+(C*t-L*s.ice[i])*weights[i],0);}
export function frozen(x,{years=5,stepDays=1,day=0,...opts}={}){
  if(!Number.isInteger(years)||years<1||years>100||!Number.isInteger(1/stepDays))throw Error('period');
  let s=begin(x.atmosphere.state.air,x.temp);s.day=day;
  const C=opts.capacity??2e6,m0=sumQ(s.q),h0=enthalpy(s,C),last=stats(),all=stats(),t0=day+(years-1)*YEAR;
  for(let k=0;k<years*YEAR/stepDays;k++){
    s=runStep(s,opts,stepDays*DAY);const mass=sumQ(s.q)+capBurden(s.ice);
    update(all,s,k,stepDays*DAY,mass,m0,day);
    if(s.day>t0)update(last,s,k,stepDays*DAY,mass,m0,t0);
  }
  return {opening:{day,P:m0,pCO2:partial(x.atmosphere.state.air),T:x.temp,northIce:0,southIce:0},years,stepDays,
    last:reportStats(last),all:reportStats(all),globalNetBudgetErrorJm2:enthalpy(s,C)-h0-all.netJm2,
    ending:{P:sumQ(s.q),pCO2:partial(s.q),caps:caps(s.ice)}};
}
export function replay(ctx,{years=6,horizonDays=years*YEAR,stepDays=1,backPressure='air+caps',...opts}={}){
  if(!['air','air+caps'].includes(backPressure)||!Number.isInteger(years)||years<1||years>40||!Number.isInteger(1/stepDays)||!Number.isInteger(horizonDays)||horizonDays<YEAR||horizonDays>36525)throw Error('replay mode');
  const {spec,stepAtmosphere,v6Escape}=ctx,first=ctx.sample(0);
  let ledger=structuredClone(first.atmosphere.state),s=begin(ledger.air,first.temp),carry=null;
  const all=stats(),last=stats(),snap=[],kept=new Set([0,8,45,180,365,687,1374,3652,horizonDays]);
  const m0=Object.values(ledger).reduce((a,r)=>a+sumQ(r),0),C=opts.capacity??2e6,h0=enthalpy(s,C);
  const record=()=>{if(kept.has(s.day))snap.push({day:s.day,P:sumQ(s.q),pCO2:partial(s.q),caps:caps(s.ice),
      deep:sumQ(ledger.deep),canonicalPressure:ctx.sample(s.day).pressure});};
  record();
  for(let d=0;d<horizonDays;d++){
    const f=ctx.boundary(d),P=sumQ(ledger.air),ice=capBurden(s.ice),open=Math.max(0,198-P);
    // stepAtmosphere already multiplies (198-P_air) exactly once. Volatiles ratio selects its
    // counterfactual driving pressure without modifying source code or minting any stock.
    const multiplier=backPressure==='air'?1:open>0?Math.max(0,open-ice)/open:0;
    const gas=stepAtmosphere(ledger,{weather:f.weather,volatiles:spec.chapters[0].volatiles*multiplier,
      initialGasMbarEq:spec.geology.gasMbarEq,oxygenOxidationFraction:f.oxidation,
      escapeOperator:v6Escape,compensateEscape:true,escapeCarry:carry});
    ledger=gas.state;carry=gas.escapeCarry;s.q={...ledger.air};
    const nonAir=sumQ(ledger.deep)+sumQ(ledger.bound)+sumQ(ledger.escaped);
    // The heat-degree equivalent is NOT an observed flux. We spend it exactly once,
    // adopting the declared constant slab C and uniform distribution only in this test.
    for(let i=0;i<1/stepDays;i++){
      s=runStep(s,opts,stepDays*DAY,f.heatK*C/DAY);
      const m=sumQ(s.q)+capBurden(s.ice)+nonAir;
      update(all,s,d,stepDays*DAY,m,m0,0);
      if(d>=horizonDays-YEAR)update(last,s,d,stepDays*DAY,m,m0,horizonDays-YEAR);
    }
    ledger.air=s.q;record();
  }
  return {horizonDays,yearsOnMars:horizonDays/YEAR,backPressure,stepDays,all:reportStats(all),last:reportStats(last),snap,
    globalNetBudgetErrorJm2:enthalpy(s,C)-h0-all.netJm2,
    ending:{P:sumQ(s.q),pCO2:partial(s.q),deep:sumQ(ledger.deep),caps:caps(s.ice)}};
}
