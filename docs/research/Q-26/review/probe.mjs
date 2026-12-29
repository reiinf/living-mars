// Independent seeded SI fixtures. Outputs NDJSON, not part of compact archive.
// node probe.mjs /path/to/solver/infiltration.mjs > /tmp/q26.jsonl
import {resolve} from 'node:path';import {pathToFileURL} from 'node:url';import assert from 'node:assert/strict';
const {advance,elapsed,sealedCapacity}=await import(pathToFileURL(resolve(process.argv[2]||'q26-solver/docs/research/Q-26/solver/infiltration.mjs')));
const base={areaM2:.2,depthM:.18,deltaTheta:.35,viscosityPaS:.001,densityKgM3:1030,ambientPa:100000,vaporPa:2000,permeabilityM2:2e-12,gravityMS2:3.71,capillaryPa:350,pondAreaM2:.12,directionDownCos:1,externalDiffPa:0,headMode:'falling',imposedHeadM:0,connected:true,gasVent:'open',allowUnsupportedTension:false};
function state(p,z,dV,ds=.1,rs=.02){const rm=z*p.areaM2*p.deltaTheta*p.densityKgM3,dm=dV*p.densityKgM3;return {frontM:z,receiverWaterKg:rm*(1-rs),receiverSaltKg:rm*rs,receiverTracerMol:rm*.001,donorWaterKg:dm*(1-ds),donorSaltKg:dm*ds,donorTracerMol:dm*.003};}
function add(id,p,s,t,gas=null){const hold=JSON.stringify([p,s]);const a=advance(s,p,t),b=advance(s,p,t/2),c=advance(b,p,t-t/2);assert.equal(JSON.stringify([p,s]),hold);let sealed=null;if(gas!==null)sealed=sealedCapacity(s,p,gas);console.log(JSON.stringify({id,p,s,t,a,split:c,gas,sealed}));}
const cases=[
 ['zero-g-washburn',{gravityMS2:0}],['zero-suction-gravity-linear',{capillaryPa:0,headMode:'fixed',imposedHeadM:0}],['no-gradient',{capillaryPa:0,gravityMS2:0}],['impermeable',{permeabilityM2:0}],['disconnected',{connected:false}],['upward-stall',{directionDownCos:-1,headMode:'fixed',imposedHeadM:0}],['beta-exactly-zero',{pondAreaM2:.2*.35}],['beta-nearly-zero',{pondAreaM2:.2*.35*(1+1e-12)}],['fixed-pond',{headMode:'fixed',imposedHeadM:.15}],['falling-head-tiny-area',{pondAreaM2:.001}],['tension-blocked',{ambientPa:5000,capillaryPa:4000,vaporPa:2000}],['tension-hypothetical',{ambientPa:5000,capillaryPa:4000,vaporPa:2000,allowUnsupportedTension:true}],['bulk-unstable',{ambientPa:600,vaporPa:1000,allowUnsupportedTension:true}],['upward-zero-drive',{headMode:'fixed',capillaryPa:0,directionDownCos:-1}],['adverse-inlet',{externalDiffPa:-2e4}],['horizontal-head',{directionDownCos:0,headMode:'fixed',capillaryPa:0,imposedHeadM:.15}],['horizontal-no-head',{directionDownCos:0,headMode:'fixed',capillaryPa:0,imposedHeadM:0}],['no-gravity-no-capillary-forced',{gravityMS2:0,capillaryPa:0,externalDiffPa:150}],['zero-time',{}],['dry-donor',{}],['receiver-full',{}],['saturation-cap',{}],['donor-limit',{}]
];for(const [id,q] of cases){const p={...base,...q};const z=id==='receiver-full'?p.depthM:0, V=id==='dry-donor'?0:id==='donor-limit'?.0001:.04,t=id==='zero-time'?0:1e6,s=state(p,z,V);add(id,p,s,t,(p.depthM-z)*p.areaM2*p.deltaTheta*1.1+1e-9);}
// Sato analytic zero-head controls, independent of flight h(t) and actual measurements.
for(const [d,C,L] of [[.2,36.71,63],[.4,56.21,20.5],[.6,82.19,7.9]])for(const g of [0,1.86,3.73,9.81])for(const z of [.015,.02]){
  const p={...base,densityKgM3:1000,areaM2:Math.PI*.012**2,depthM:.136,deltaTheta:.36,gravityMS2:g,capillaryPa:1000*9.81*L/1000,directionDownCos:-1,headMode:'fixed',imposedHeadM:0,permeabilityM2:(C/1e6)/(1000*9.81*L/1000)*base.viscosityPaS*.36};const s=state(p,z,.0001,0,0);add(`sato-${d}-${g}-${z}`,p,s,30);
}
let rng=0x5EEDACE; const rand=()=>{rng=(1664525*rng+1013904223)>>>0;return rng/4294967296;};const pick=a=>a[Math.floor(rand()*a.length)],log=(a,b)=>a*(b/a)**rand();
for(let i=0;i<420;i++){
 const p={...base,areaM2:log(.0001,1.3),depthM:log(.015,3),deltaTheta:.08+.52*rand(),viscosityPaS:log(.0009,.025),densityKgM3:1000+200*rand(),ambientPa:pick([600,6000,1e5]),vaporPa:pick([100,400,2000]),permeabilityM2:pick([0,log(1e-17,1e-10)]),gravityMS2:pick([0,1.86,3.71,9.81]),capillaryPa:pick([0,log(.01,2e5)]),pondAreaM2:log(.0001,1.5),directionDownCos:pick([-1,0,1,2*rand()-1]),externalDiffPa:pick([0,-4000,500,13000]),headMode:pick(['falling','fixed']),imposedHeadM:rand()*.5,connected:rand()>.09,allowUnsupportedTension:rand()>.8};
 const z=pick([0,rand()*p.depthM,.98*p.depthM]),V=pick([0,log(5e-8,3)*p.areaM2*p.depthM*p.deltaTheta]),s=state(p,z,V,.2*rand(),.1*rand());
 add('random-'+i,p,s,pick([0,log(.001,1e8)]),(p.depthM-z)*p.areaM2*p.deltaTheta*(1+4*rand())+1e-12);
}
// Enforce a second, active regime so blocks do not dominate numerical coverage.
for(let i=0;i<240;i++){
 const p={...base,areaM2:log(.0001,1.3),depthM:log(.015,3),deltaTheta:.08+.52*rand(),viscosityPaS:log(.0009,.025),densityKgM3:1000+200*rand(),ambientPa:150000,vaporPa:2000,permeabilityM2:log(1e-17,1e-10),gravityMS2:pick([0,1.86,3.71,9.81]),capillaryPa:log(20,80000),pondAreaM2:log(.0001,1.5),directionDownCos:pick([-1,0,1,2*rand()-1]),externalDiffPa:0,headMode:pick(['falling','fixed']),imposedHeadM:rand()*.5,connected:true,allowUnsupportedTension:false};
 const z=pick([0,rand()*p.depthM]),V=log(5e-5,3)*p.areaM2*p.depthM*p.deltaTheta,s=state(p,z,V,.2*rand(),.1*rand());
 add('active-'+i,p,s,log(.01,1e8),(p.depthM-z)*p.areaM2*p.deltaTheta*(1+4*rand())+1e-12);
}
// Separate exact elapsed inversions (test very small beta, positive and negative signed).
for(let i=0;i<200;i++){const z0=pick([0,log(.001,1)]),d=log(1e-8,1),z1=z0+d,alpha=log(.01,1e6),beta=pick([0,1e-12,-1e-12,-alpha/z1*.99,alpha/z1*.99,log(1e-6,1e5)]),M=log(1e-12,1e-3);let v=elapsed(z0,z1,alpha,beta,M);console.log(JSON.stringify({id:'elapsed-'+i,call:'elapsed',z0,z1,alpha,beta,M,v}));}
