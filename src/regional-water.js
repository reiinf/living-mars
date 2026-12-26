// Q-03D: an isolated, closed regional H2O experiment; never wire its result into a live ledger.
// Stocks are total kg on explicitly sized patches. Thermal/work budgets belong to ONE run.
import {saturationOverIcePa} from './early-niche.js';
const TM=273.16, PT=611.657, RV=461.5, G=3.71, LF=334000, LS=2834000,
      CPI=2000, CPV=1850; // J/kg, J/(kg K); constant-cp approximation about the triple point.
const N=(key,n,min=0)=>{if(!Number.isFinite(n)||n<min)throw new RangeError(key);return n;};
const pos=(key,n)=>{N(key,n);if(!n)throw new RangeError(key);return n;};
const sum=a=>a.reduce((x,y)=>x+y,0);
const field=(o,k)=>N(k,o[k]);
// Compute a nonnegative stock's proportional outputs from a single opening snapshot.
// The largest possible fraction is one even on a branching network.
const ration=(have,want)=>want>have?have/want:1;

/** mode 'frost': a cold/warmer-ice pair with wind exchange but NO liquid.
 * mode 'melt': a conditional pure-liquid, isothermal, saturated short stream at TM;
 * not a brine, evaporation, infiltration-rate or river forecast. The two are alternative
 * experiments, never layers to add. Unknown patch area is not allowed; region area remains unknown. */
export function createRegionalWaterExperiment({mode,airK,windWorkJ,cells,links}) {
  if(!['frost','melt'].includes(mode)||!Array.isArray(cells)||cells.length<2||!Array.isArray(links))throw new RangeError('network');
  const cold=mode==='frost';
  pos('airK',airK);if(airK<110||airK>300)throw new RangeError('airK outside experiment');
  N('windWorkJ',windWorkJ);
  if(!cold&&windWorkJ!==0)throw new RangeError('melt has no wind forcing');
  const ids=new Map();
  const c=cells.map((a,i)=>{
    if(!a||typeof a.id!=='string'||!a.id||ids.has(a.id)||!Number.isFinite(a.elevationM))throw new RangeError('id/elevation');
    ids.set(a.id,i);const areaM2=pos('patch area (unknown is not 1)',a.areaM2);
    const iceK=pos('iceK',a.iceK);if(iceK<=110||iceK>TM)throw new RangeError('iceK outside range');
    const heatJ=field(a,'heatJ'),sinkJ=field(a,'sinkJ'),heatW=field(a,'heatW'),sinkW=field(a,'sinkW');
    const ice=field(a,'iceKg'),vapor=field(a,'vaporKg'),liquid=field(a,'liquidKg');
    if(cold&&liquid||!cold&&(sinkJ||sinkW))throw new RangeError('phase outside experiment');
    const hI=CPI*(iceK-TM),hV=LS+CPV*(airK-TM); // frost ice at iceK, vapour at common airK; liquid in transit at TM.
    const vol=pos('finite headspace',areaM2*pos('airDepthM',a.airDepthM));
    let target=null,hold=null,bed=null,pDry=null;
    if(cold){target=N('saturation stock',saturationOverIcePa(iceK)*vol/(RV*airK));}
    else{
      hold=N('retained kg',field(a,'retentionKgM2')*areaM2);
      pDry=field(a,'dryGasPressurePa');bed=pos('bedK',a.bedK);
    }
    return {id:a.id,z:a.elevationM,areaM2,vol,target,hold,pDry,bed,heatW,sinkW,hI,hV,initial:{ice,vapor,liquid,heatJ,sinkJ}};
  });
  const seen=new Set(),es=links.map(e=>{
    const i=ids.get(e.from),j=ids.get(e.to);
    if(i===undefined||j===undefined||i===j)throw new RangeError('invalid edge');
    const key=cold?[i,j].sort((a,b)=>a-b).join(':'):`${i}:${j}`;
    if(seen.has(key))throw new RangeError('duplicate edge');seen.add(key);
    return {i,j,cap:field(e,cold?'exchangeM3s':'capacityKgS')};
  });
  const initial=()=>({patches:c.map(a=>({...a.initial})),windWorkJ,dissipatedJ:0,sinkAbsorbedJ:0});
  function inventory(s){
    let massKg=0,thermalJ=0,potentialJ=0,heatLeftJ=0;
    s.patches.forEach((v,i)=>{const a=c[i],m=v.ice+v.liquid+v.vapor;massKg+=m;potentialJ+=m*G*a.z;
      thermalJ+=v.ice*a.hI+v.liquid*LF+v.vapor*a.hV;heatLeftJ+=v.heatJ;});
    return {massKg,thermalJ,potentialJ,energyJ:thermalJ+potentialJ+heatLeftJ+s.windWorkJ+s.dissipatedJ+s.sinkAbsorbedJ};
  }
  function advance(old,seconds){
    N('seconds',seconds);if(!Array.isArray(old?.patches)||old.patches.length!==c.length)throw new RangeError('snapshot');
    for(const v of old.patches){for(const k of ['ice','liquid','vapor','heatJ','sinkJ'])field(v,k);if(cold&&v.liquid!==0)throw new RangeError('snapshot phases');}
    for(const k of ['windWorkJ','dissipatedJ','sinkAbsorbedJ'])field(old,k);
    const s={...old,patches:old.patches.map(v=>({...v}))},before=inventory(old);
    // Fixed finite headspace: Mars-like dry air does not silently acquire a saturation bath.
    // Outside this deliberately narrow no-loss window, transient flow is unresolved, not disproved.
    const windows=c.map((a,i)=>{if(cold)return null;const e=s.patches[i].vapor*RV*airK/a.vol;
      return a.bed<TM?'cold-bed':a.pDry+e<=PT?'low-total-pressure':Math.abs(e-PT)>.01?'humidity-outside-no-evaporation-test':a.bed>TM+.01?'outside-isothermal-front':null;});
    const phases=c.map((a,i)=>({id:a.id,meltKg:0,sublimedKg:0,frostKg:0,absorbedJ:0,releasedJ:0,blocked:windows[i]}));
    const flux=a=>{const v=s.patches[a],m=c[a],f=phases[a];
      const heating=Math.min(v.heatJ,m.heatW*seconds/2),cooling=Math.min(v.sinkJ,m.sinkW*seconds/2);
      if(cold){const d=m.target-v.vapor,latent=m.hV-m.hI;
        if(d>0){const kg=Math.min(d,v.ice,heating/latent),q=kg*latent;v.ice-=kg;v.vapor+=kg;v.heatJ=Math.max(0,v.heatJ-q);f.absorbedJ+=q;f.sublimedKg+=kg;}
        else if(d<0){const kg=Math.min(-d,v.vapor,cooling/latent),q=kg*latent;v.vapor-=kg;v.ice+=kg;v.sinkJ=Math.max(0,v.sinkJ-q);s.sinkAbsorbedJ+=q;f.releasedJ+=q;f.frostKg+=kg;}
      }else if(!windows[a]){const cost=LF-m.hI,kg=Math.min(v.ice,heating/cost),q=kg*cost;
        v.ice-=kg;v.liquid+=kg;v.heatJ=Math.max(0,v.heatJ-q);f.absorbedJ+=q;f.meltKg+=kg;}
    };
    // Half phase step, simultaneous transport from frozen donor stocks, half phase step.
    // Inflow cannot go on to a second edge during the same transport sweep.
    c.forEach((_,i)=>flux(i));
    const outgoing=c.map(()=>0),edges=es.map(e=>{let {i,j}=e,kg=0;
      if(cold){const vi=c[i].vol,vj=c[j].vol,k=1/vi+1/vj;
        // Exact concentration relaxation for two fixed, well-mixed boxes exchanging
        // equal air volumes. Not one-way transport of all air out of a box.
        const volume=-Math.expm1(-k*e.cap*seconds)/k;
        const diff=s.patches[i].vapor/vi-s.patches[j].vapor/vj;
        if(diff<0)[i,j]=[j,i];kg=volume*Math.abs(diff);
      }else if(c[i].z>c[j].z&&!windows[i]&&!windows[j]){kg=e.cap*seconds;}
      N('edge request',kg);outgoing[i]+=kg;return {i,j,kg};
    });
    const stock=cold?'vapor':'liquid';
    for(const e of edges){const i=e.i,v=s.patches[i][stock];e.kg*=ration(cold?v:Math.max(0,v-c[i].hold),outgoing[i]);}
    const work=sum(edges.map(e=>e.kg*G*Math.max(0,c[e.j].z-c[e.i].z)));
    const workFactor=ration(s.windWorkJ,work),out=c.map(()=>0),inc=c.map(()=>0),moves=[];let spent=0;
    for(const e of edges){const {i,j}=e,dz=c[j].z-c[i].z;
      const kg=e.kg*(dz>0?workFactor:1),q=kg*G*dz;
      out[i]+=kg;inc[j]+=kg;if(q>0)spent+=q;else s.dissipatedJ-=q;
      moves.push({from:c[i].id,to:c[j].id,phase:stock,kg,deltaPotentialJ:q});
    }
    s.windWorkJ=Math.max(0,s.windWorkJ-spent);
    c.forEach((a,i)=>{s.patches[i][stock]=Math.max(0,s.patches[i][stock]-out[i])+inc[i];});
    c.forEach((_,i)=>flux(i));const after=inventory(s);
    return {state:s,phases,moves,scope:'shadow-only',regionAreaM2:null,massResidualKg:after.massKg-before.massKg,energyResidualJ:after.energyJ-before.energyJ};
  }
  return {initial,inventory,advance};
}
