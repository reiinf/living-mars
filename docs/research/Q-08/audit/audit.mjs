import {connect,brief,snapshotEvents} from './quantities.mjs';
import {repartition,fractionAt} from './phase-law.mjs';import {sweep} from './ledger.mjs';
import {fileURLToPath} from 'node:url';import {resolve} from 'node:path';
export async function audit({candidate,days=36525}={}){
 const m=await connect(),events=snapshotEvents(m),fixed={};
 for(let age of [65,68]){const x=brief(m.rawAge(age),1,m),y=repartition({...x.waterKgM2,T:x.TgroundC,salt:x.saltKgM2.total,C:.95,pressure:x.pressureMbar});
  fixed[age]={input:x,output:y,openKg:Math.max(0,y.liquid-2.2),fixedTrequiredSaltWt:fractionAt(-x.TgroundC)};}
 const base=sweep(m,days),out={scope:'offline audit; local kg per 1 m²; not a new world, future journal, or a new surface reservoir',clockRate:30,days,events,fixed,base};
 if(candidate){const v=await connect(resolve(candidate),false,'world-v7-candidate.json');const spec=structuredClone(v.spec),orig=structuredClone(m.spec);
   for(const key of ['epoch','genesis','geology','seed','worldId'])if(JSON.stringify(spec[key])!==JSON.stringify(orig[key]))throw Error('Candidate changed initial budget or clock: '+key);
   out.candidate={pins:v.pins,events:snapshotEvents(v),ledger:sweep(v,days,m)};
 }return out;
}
// The published fixture is compact; raw stocks at each step remain available with --full, never imported by the website.
export function compact(r){
 const transition=e=>Object.fromEntries(['firstAny','oneMgOutside','stageThreshold'].map(k=>[k,{utc:e[k].utc,fullAge:e[k].firstFullAge,fullUTC:e[k].fullUTC}]));
 const keep=x=>({liquidKg:x.waterKgM2.liquid,poreKg:x.waterKgM2.pore,outsideKg:x.waterKgM2.open,areaCm2:x.areaCm2,TgroundC:x.TgroundC,H_MJm2:x.H_MJm2});
 const z={scope:r.scope,days:r.days,basis:'elapsed 86400-s model steps at 30x; all event times in UTC',V6:{events:transition(r.events),firstFull:keep(r.events.samples.firstCompleted),journalFull:keep(r.events.samples.journalCompleted),maxResiduals:r.base.maxResiduals},
   isolatedHeatControls:Object.fromEntries(Object.entries(r.fixed).map(([age,z])=>[age,{initial:keep(z.input),endpointLiquidKg:z.output.liquid,exposedKg:z.openKg,TgroundC:z.output.T,
    latentReleasedMJm2:z.output.latentReleaseMJm2,closureHeatMJm2:z.output.energyResidual,requiredSaltFractionAtInitialT:z.fixedTrequiredSaltWt}]))};
 if(r.candidate){const c=r.candidate;z.explicitV7Comparison={pins:c.pins,events:transition(c.events),firstFull:keep(c.events.samples.firstCompleted),journalFull:keep(c.events.samples.journalCompleted),
  maxResiduals:c.ledger.maxResiduals,globalExtremaOfDifference:c.ledger.envDelta,firstChangedWetAge:c.ledger.firstWetDifferenceAge,firstChangedO2Age:c.ledger.firstPartialO2DifferenceAge};}return z;
}
if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 const r=await audit({candidate:process.env.V7_ROOT,days:process.env.AUDIT_DAYS?Number(process.env.AUDIT_DAYS):36525});console.log(JSON.stringify(process.argv.includes('--full')?r:compact(r),null,2));
}
