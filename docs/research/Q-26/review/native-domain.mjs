// Independent read-only IX domain/count audit, no import of Q26 solver code.
// node native-domain.mjs /path/to/IX /path/to/Q26/results.json
import fs from 'node:fs';import {resolve,join} from 'node:path';import {pathToFileURL} from 'node:url';import assert from 'node:assert/strict';
const repo=resolve(process.argv[2]||'mars-q25-basis'),file=resolve(process.argv[3]||'q26-solver/docs/research/Q-26/solver/results.json');const d=JSON.parse(fs.readFileSync(file));
const {createWorld,DAY}=await import(pathToFileURL(join(repo,'src/world.js')));const spec=JSON.parse(fs.readFileSync(join(repo,'data/world.json')));
assert.equal(spec.historyRevision,'coupled-water-genesis-v1');const w=createWorld(spec),map={},rows=[];let n=0,error=0;
const Pst=T=>611.657*Math.exp(2500/.4615*(1/273.16-1/(T+273.15))); // same IX convention in kJ vs J ratios
for(let age=0;age<=36525;age++){let s=w.sample(w.epoch+age*DAY);for(let i=0;i<3;i++){
 let h=s.hydrology.sites[i],g=s.geochemistry.sites[i],id=g.siteId,di=h.diagnostics,W=h.liquid,ex=di.exposedLiquidKgM2,m=g.saltMolKgWater,T=h.groundTempC,P=g.localPressureMbar*100;
 let a=map[id]??={phase:{},cases:{},apparentTotalWaterKg:h.ice+h.vapor+W,initialSaltKg:g.saltTotalKgM2,maxWaterMassDriftKg:0,maxSaltDriftKg:0,maxSaltPartitionErrorKg:0,maxExposedKg:0};
 let phase=W===0?'no-liquid':ex===0?'no-exposed-donor':!di.bulkCanRetainLiquid?'native-phase-not-supported':T<0||T>25||!(m>=0&&m<=1)?'outside-warm-fluid-interval':P<Pst(T)?'bulk-pressure-unsupported':'conditional-warm-exposed';
 a.phase[phase]=(a.phase[phase]??0)+1;a.maxWaterMassDriftKg=Math.max(a.maxWaterMassDriftKg,Math.abs(h.ice+h.vapor+W-a.apparentTotalWaterKg));a.maxSaltDriftKg=Math.max(a.maxSaltDriftKg,Math.abs(g.saltTotalKgM2-a.initialSaltKg));a.maxExposedKg=Math.max(a.maxExposedKg,ex);
 const retained=di.poreRetainedKgM2;assert(Math.abs(ex+retained-W)<1e-10);assert(ex>=0&&retained>=0);
 if(phase==='conditional-warm-exposed'){const rs=g.dissolvedSaltKgM2*ex/W;a.maxSaltPartitionErrorKg=Math.max(a.maxSaltPartitionErrorKg,Math.abs(rs+g.dissolvedSaltKgM2*retained/W-g.dissolvedSaltKgM2));for(const [mode,o] of Object.entries(d.scenarioInputs)){const b=a.cases[mode]??={qualified:0,unsupported:0};if(P-o.capillaryPa<Pst(T))b.unsupported++;else b.qualified++;}}
 if(age===d.exampleAge){const x=d.example.find(z=>z.row.site===id);assert.equal(x.classification,phase);for(const [k,v] of Object.entries({waterKg:W,exposedWaterKg:ex,dissolvedSaltKg:g.dissolvedSaltKgM2,drySaltKg:g.undissolvedSaltKgM2,groundC:T,saltMolal:m,ambientPa:P,iceKg:h.ice,vaporKg:h.vapor}))assert.equal(x.row[k],v);rows.push(x.row);}
}}
for(const [id,a] of Object.entries(map)){const z=d.native[id];assert.deepEqual(a.phase,z.phaseCounts);assert.equal(Object.values(a.phase).reduce((a,v)=>a+v,0),36526);
 for(const [key,v] of Object.entries(z.outputs)){let b=a.cases[key]??{qualified:0,unsupported:0};assert.equal(v.admissibleCount,b.qualified);assert.equal(v.unsupportedCount,b.unsupported);assert.equal(v.water.n,b.qualified);assert.equal(v.salt.n,b.qualified);if(b.qualified){assert(v.water.min>=0&&v.water.max<=z.sourceWater.max+1e-10);assert(v.fraction.min>=0&&v.fraction.max<=1+1e-10);assert(v.front.max<=d.scenarioInputs[key].depthM+1e-12);error=Math.max(error,v.waterClosure.max,v.saltClosure.max);n++;}}
}
console.log(JSON.stringify({reference:d.base,scope:'Exact native daily phase eligibility and pressure gate; independent stock splits and all reported scenario admission counts; no capillary material inference.',counts:map,maxExportMassClosureKg:error,nonemptyScenarioCount:n,exampleNativeRows:rows},null,2));
